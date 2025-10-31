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

/** \file     UnitTool.cpp
 *  \brief    defines operations for basic units
 */

#include "UnitTools.h"

#include "CommonDef.h"
#include "dtrace_next.h"

#include "Unit.h"
#include "Slice.h"
#include "Picture.h"

#include <utility>
#include <algorithm>

#if GREEN_METADATA_SEI_ENABLED
#include <fstream>
#endif
// CS tools

bool CS::isDualITree( const CodingStructure &cs )
{
  return cs.slice->isIntra() && !cs.pcv->ISingleTree;
}

UnitArea CS::getArea( const CodingStructure &cs, const UnitArea &area, const ChannelType chType )
{
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  return isDualITree(cs) ? area.singleChan(chType) : area;
#else
  return isDualITree( cs ) || cs.treeType != TREE_D ? area.singleChan( chType ) : area;
#endif
}
#if EIP
void CS::saveTemporalEipModel(CodingStructure &cs)
{
  if (cs.area.Y().area() > 0)
  {
    EipModelIdxBuf eipIdxBuf = cs.getEipIdxBuf(cs.area.Y());
    eipIdxBuf.fill(0);
  }
  cs.m_eipModelLUT.resize(0);

  int idx = 0;
  for (CodingUnit *cu : cs.cus)
  {
    if (cu->Y().valid()&& cu->eipFlag)
    {
      EipModelCandidate eipModel = cu->eipModel;
      cs.m_eipModelLUT.push_back(eipModel);
      idx++;
      EipModelIdxBuf eipIdxBuf = cu->cs->getEipIdxBuf(cu->Y());
      eipIdxBuf.fill(idx);
    }
  }
}
#endif

#if MULTI_PASS_DMVR
void CS::setMultiPassDmvrRefinedMotionField(CodingStructure &cs)
{
#if REFINED_MV_PROPAGATION
  return;
#else
  for (CodingUnit *cu : cs.cus)
  {
    for (auto &pu : CU::traversePUs(*cu))
    {
      if (pu.bdmvrRefine)
      {
        MotionInfo* puMotionInfoPtr = pu.getMotionBuf().buf;
        ptrdiff_t puMotionInfoIncrRow = 1, puMotionInfoIncrColumn = pu.getMotionBuf().stride - (pu.lumaSize().width >> MIN_CU_LOG2);
        for (int y = 0; y < (pu.lumaSize().height >> MIN_CU_LOG2); y++)
        {
          for (int x = 0; x < (pu.lumaSize().width >> MIN_CU_LOG2); x++)
          {
            puMotionInfoPtr->mv[0] += puMotionInfoPtr->dmvrDeltaMvL0;
            puMotionInfoPtr->mv[1] -= puMotionInfoPtr->dmvrDeltaMvL0;
            puMotionInfoPtr += puMotionInfoIncrRow;
          }
          puMotionInfoPtr += puMotionInfoIncrColumn;
        }
      }
    }
  }
#endif
}
#else
void CS::setRefinedMotionField(CodingStructure &cs)
{
  for (CodingUnit *cu : cs.cus)
  {
    for (auto &pu : CU::traversePUs(*cu))
    {
      if (PU::checkDMVRCondition(pu))
      {
        PredictionUnit subPu = pu;
        const int      dy    = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
        const int      dx    = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
        Position       puPos = pu.lumaPos();
        int            num   = 0;

        for (int y = puPos.y; y < (puPos.y + pu.lumaSize().height); y = y + dy)
        {
          for (int x = puPos.x; x < (puPos.x + pu.lumaSize().width); x = x + dx)
          {
            subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));
            subPu.mv[0] = pu.mv[0];
            subPu.mv[1] = pu.mv[1];
            subPu.mv[REF_PIC_LIST_0] += pu.mvdL0SubPu[num];
            subPu.mv[REF_PIC_LIST_1] -= pu.mvdL0SubPu[num];
            subPu.mv[REF_PIC_LIST_0].clipToStorageBitDepth();
            subPu.mv[REF_PIC_LIST_1].clipToStorageBitDepth();
            pu.mvdL0SubPu[num].setZero();
            num++;
            PU::spanMotionInfo(subPu);
          }
        }
      }
    }
  }
}
#endif
// CU tools

bool CU::getRprScaling(const SPS *sps, const PPS *curPPS, Picture *refPic, ScalingRatio &scalingRatio)
{
  const int subWidthC  = SPS::getWinUnitX(sps->getChromaFormatIdc());
  const int subHeightC = SPS::getWinUnitY(sps->getChromaFormatIdc());

  const Window& curScalingWindow = curPPS->getScalingWindow();

  const int curLeftOffset   = subWidthC * curScalingWindow.getWindowLeftOffset();
  const int curRightOffset  = subWidthC * curScalingWindow.getWindowRightOffset();
  const int curTopOffset    = subHeightC * curScalingWindow.getWindowTopOffset();
  const int curBottomOffset = subHeightC * curScalingWindow.getWindowBottomOffset();

  // Note: 64-bit integers are used for sizes such as to avoid possible overflows in corner cases
  const int64_t curPicScalWinWidth  = curPPS->getPicWidthInLumaSamples() - (curLeftOffset + curRightOffset);
  const int64_t curPicScalWinHeight = curPPS->getPicHeightInLumaSamples() - (curTopOffset + curBottomOffset);

  const Window& refScalingWindow = refPic->getScalingWindow();

  const int refLeftOffset   = subWidthC * refScalingWindow.getWindowLeftOffset();
  const int refRightOffset  = subWidthC * refScalingWindow.getWindowRightOffset();
  const int refTopOffset    = subHeightC * refScalingWindow.getWindowTopOffset();
  const int refBottomOffset = subHeightC * refScalingWindow.getWindowBottomOffset();

  const int64_t refPicScalWinWidth  = refPic->getPicWidthInLumaSamples() - (refLeftOffset + refRightOffset);
  const int64_t refPicScalWinHeight = refPic->getPicHeightInLumaSamples() - (refTopOffset + refBottomOffset);

  CHECK(curPicScalWinWidth * 2 < refPicScalWinWidth,
        "curPicScalWinWidth * 2 shall be greater than or equal to refPicScalWinWidth");
  CHECK(curPicScalWinHeight * 2 < refPicScalWinHeight,
        "curPicScalWinHeight * 2 shall be greater than or equal to refPicScalWinHeight");
  CHECK(curPicScalWinWidth > refPicScalWinWidth * 8,
        "curPicScalWinWidth shall be less than or equal to refPicScalWinWidth * 8");
  CHECK(curPicScalWinHeight > refPicScalWinHeight * 8,
        "curPicScalWinHeight shall be less than or equal to refPicScalWinHeight * 8");

  scalingRatio.x =
    (int) (((refPicScalWinWidth << ScalingRatio::BITS) + (curPicScalWinWidth >> 1)) / curPicScalWinWidth);
  scalingRatio.y =
    (int) (((refPicScalWinHeight << ScalingRatio::BITS) + (curPicScalWinHeight >> 1)) / curPicScalWinHeight);

  const int maxPicWidth  = sps->getMaxPicWidthInLumaSamples();    // sps_pic_width_max_in_luma_samples
  const int maxPicHeight = sps->getMaxPicHeightInLumaSamples();   // sps_pic_height_max_in_luma_samples
  const int curPicWidth  = curPPS->getPicWidthInLumaSamples();    // pps_pic_width_in_luma_samples
  const int curPicHeight = curPPS->getPicHeightInLumaSamples();   // pps_pic_height_in_luma_samples

  const int picSizeIncrement = std::max((int) 8, (1 << sps->getLog2MinCodingBlockSize()));   // Max(8, MinCbSizeY)

  CHECK((curPicScalWinWidth * maxPicWidth) < refPicScalWinWidth * (curPicWidth - picSizeIncrement),
        "(curPicScalWinWidth * maxPicWidth) should be greater than or equal to refPicScalWinWidth * (curPicWidth - "
        "picSizeIncrement))");
  CHECK((curPicScalWinHeight * maxPicHeight) < refPicScalWinHeight * (curPicHeight - picSizeIncrement),
        "(curPicScalWinHeight * maxPicHeight) should be greater than or equal to refPicScalWinHeight * (curPicHeight - "
        "picSizeIncrement))");

  CHECK(curLeftOffset < -curPicWidth * 15, "The value of SubWidthC * pps_scaling_win_left_offset shall be greater "
                                           "than or equal to -pps_pic_width_in_luma_samples * 15");
  CHECK(curLeftOffset >= curPicWidth,
        "The value of SubWidthC * pps_scaling_win_left_offset shall be less than pps_pic_width_in_luma_samples");
  CHECK(curRightOffset < -curPicWidth * 15, "The value of SubWidthC * pps_scaling_win_right_offset shall be greater "
                                            "than or equal to -pps_pic_width_in_luma_samples * 15");
  CHECK(curRightOffset >= curPicWidth,
        "The value of SubWidthC * pps_scaling_win_right_offset shall be less than pps_pic_width_in_luma_samples");

  CHECK(curTopOffset < -curPicHeight * 15, "The value of SubHeightC * pps_scaling_win_top_offset shall be greater "
                                           "than or equal to -pps_pic_height_in_luma_samples * 15");
  CHECK(curTopOffset >= curPicHeight,
        "The value of SubHeightC * pps_scaling_win_top_offset shall be less than pps_pic_height_in_luma_samples");
  CHECK(curBottomOffset < (-curPicHeight) * 15, "The value of SubHeightC * pps_scaling_win_bottom_offset shall be "
                                                "greater than or equal to -pps_pic_height_in_luma_samples * 15");
  CHECK(curBottomOffset >= curPicHeight,
        "The value of SubHeightC * pps_scaling_win_bottom_offset shall be less than pps_pic_height_in_luma_samples");

  CHECK(curLeftOffset + curRightOffset < -curPicWidth * 15,
        "The value of SubWidthC * ( pps_scaling_win_left_offset + pps_scaling_win_right_offset ) shall be greater than "
        "or equal to -pps_pic_width_in_luma_samples * 15");
  CHECK(curLeftOffset + curRightOffset >= curPicWidth,
        "The value of SubWidthC * ( pps_scaling_win_left_offset + pps_scaling_win_right_offset ) shall be less than "
        "pps_pic_width_in_luma_samples");
  CHECK(curTopOffset + curBottomOffset < -curPicHeight * 15,
        "The value of SubHeightC * ( pps_scaling_win_top_offset + pps_scaling_win_bottom_offset ) shall be greater "
        "than or equal to -pps_pic_height_in_luma_samples * 15");
  CHECK(curTopOffset + curBottomOffset >= curPicHeight,
        "The value of SubHeightC * ( pps_scaling_win_top_offset + pps_scaling_win_bottom_offset ) shall be less than "
        "pps_pic_height_in_luma_samples");

  return refPic->isRefScaled( sps, curPPS );
}

void CU::checkConformanceILRP(Slice *slice)
{
  const int numRefList = slice->isInterB() ? 2 : 1;

  int currentSubPicIdx = NOT_VALID;

  // derive sub-picture index for the current slice
  for( int subPicIdx = 0; subPicIdx < slice->getPic()->cs->sps->getNumSubPics(); subPicIdx++ )
  {
    if( slice->getPic()->cs->pps->getSubPic( subPicIdx ).getSubPicID() == slice->getSliceSubPicId() )
    {
      currentSubPicIdx = subPicIdx;
      break;
    }
  }

  CHECK( currentSubPicIdx == NOT_VALID, "Sub-picture was not found" );

  if( !slice->getPic()->cs->sps->getSubPicTreatedAsPicFlag( currentSubPicIdx ) )
  {
    return;
  }

  //constraint 1: The picture referred to by each active entry in RefPicList[ 0 ] or RefPicList[ 1 ] has the same subpicture layout as the current picture
  bool isAllRefSameSubpicLayout = true;
  for (int refList = 0; refList < numRefList; refList++) // loop over l0 and l1
  {
    RefPicList  eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

    for (int refIdx = 0; refIdx < slice->getNumRefIdx(eRefPicList); refIdx++)
    {
      const Picture* refPic = slice->getRefPic( eRefPicList, refIdx );

      if( refPic->subPictures.size() != slice->getPic()->cs->pps->getNumSubPics() )
      {
        isAllRefSameSubpicLayout = false;
        refList = numRefList;
        break;
      }
      else
      {
        for( int i = 0; i < refPic->subPictures.size(); i++ )
        {
          const SubPic& refSubPic = refPic->subPictures[i];
          const SubPic& curSubPic = slice->getPic()->cs->pps->getSubPic( i );

          if( refSubPic.getSubPicWidthInCTUs() != curSubPic.getSubPicWidthInCTUs()
            || refSubPic.getSubPicHeightInCTUs() != curSubPic.getSubPicHeightInCTUs()
            || refSubPic.getSubPicCtuTopLeftX() != curSubPic.getSubPicCtuTopLeftX()
            || refSubPic.getSubPicCtuTopLeftY() != curSubPic.getSubPicCtuTopLeftY()
            || ( refPic->layerId != slice->getPic()->layerId && refSubPic.getSubPicID() != curSubPic.getSubPicID() )
            || refSubPic.getTreatedAsPicFlag() != curSubPic.getTreatedAsPicFlag())
          {
            isAllRefSameSubpicLayout = false;
            refIdx = slice->getNumRefIdx(eRefPicList);
            refList = numRefList;
            break;
          }
        }

        // A picture with different sub-picture ID of the collocated sub-picture cannot be used as an active reference picture in the same layer
        if( refPic->layerId == slice->getPic()->layerId )
        {
          isAllRefSameSubpicLayout = isAllRefSameSubpicLayout && refPic->subPictures[currentSubPicIdx].getSubPicID() == slice->getSliceSubPicId();
        }
      }
    }
  }

  //constraint 2: The picture referred to by each active entry in RefPicList[ 0 ] or RefPicList[ 1 ] is an ILRP for which the value of sps_num_subpics_minus1 is equal to 0
  if (!isAllRefSameSubpicLayout)
  {
    for (int refList = 0; refList < numRefList; refList++) // loop over l0 and l1
    {
      const RefPicList eRefPicList = refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0;
      for (int refIdx = 0; refIdx < slice->getNumRefIdx(eRefPicList); refIdx++)
      {
        const Picture* refPic = slice->getRefPic( eRefPicList, refIdx );
        CHECK( refPic->layerId == slice->getPic()->layerId || refPic->subPictures.size() > 1, "The inter-layer reference shall contain a single subpicture or have same subpicture layout with the current picture" );
      }
    }
  }

  return;
}

bool CU::isSameSlice(const CodingUnit& cu, const CodingUnit& cu2)
{
  return cu.slice->getIndependentSliceIdx() == cu2.slice->getIndependentSliceIdx();
}

bool CU::isSameTile(const CodingUnit& cu, const CodingUnit& cu2)
{
  return cu.tileIdx == cu2.tileIdx;
}

bool CU::isSameSliceAndTile(const CodingUnit& cu, const CodingUnit& cu2)
{
  return ( cu.slice->getIndependentSliceIdx() == cu2.slice->getIndependentSliceIdx() ) && ( cu.tileIdx == cu2.tileIdx );
}

bool CU::isSameSubPic(const CodingUnit& cu, const CodingUnit& cu2)
{
  return (cu.slice->getPPS()->getSubPicFromCU(cu).getSubPicIdx() == cu2.slice->getPPS()->getSubPicFromCU(cu2).getSubPicIdx()) ;
}

bool CU::isSameCtu(const CodingUnit& cu, const CodingUnit& cu2)
{
  const uint32_t ctuSizeBit = floorLog2(cu.cs->sps->getMaxCUWidth());

  Position pos1Ctu(cu.lumaPos().x  >> ctuSizeBit, cu.lumaPos().y  >> ctuSizeBit);
  Position pos2Ctu(cu2.lumaPos().x >> ctuSizeBit, cu2.lumaPos().y >> ctuSizeBit);

  return pos1Ctu.x == pos2Ctu.x && pos1Ctu.y == pos2Ctu.y;
}

bool CU::isLastSubCUOfCtu( const CodingUnit &cu )
{
  const Area cuAreaY =
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    CS::isDualITree(*cu.cs) ? Area(recalcPosition(cu.chromaFormat, cu.chType, ChannelType::LUMA, cu.block(cu.chType).pos()),
#else
    cu.isSepTree() ? Area(recalcPosition(cu.chromaFormat, cu.chType, ChannelType::LUMA, cu.block(cu.chType).pos()),
#endif
                          recalcSize(cu.chromaFormat, cu.chType, ChannelType::LUMA, cu.block(cu.chType).size()))
                   : (const Area &) cu.Y();

  return ( ( ( ( cuAreaY.x + cuAreaY.width  ) & cu.cs->pcv->maxCUWidthMask  ) == 0 || cuAreaY.x + cuAreaY.width  == cu.cs->pps->getPicWidthInLumaSamples()  ) &&
           ( ( ( cuAreaY.y + cuAreaY.height ) & cu.cs->pcv->maxCUHeightMask ) == 0 || cuAreaY.y + cuAreaY.height == cu.cs->pps->getPicHeightInLumaSamples() ) );
}

uint32_t CU::getCtuAddr(const CodingUnit &cu) { return getCtuAddr(cu.block(cu.chType).lumaPos(), *cu.cs->pcv); }
#if JVET_AG0117_CABAC_SPATIAL_TUNING
bool CU::isOnCtuBottom(const CodingUnit& cu)
{
  const CodingStructure &cs = *cu.cs;
  const ComponentID compID = cu.chType == ChannelType::CHROMA ? COMPONENT_Cb : COMPONENT_Y;
  const Area& cuArea = cu.chType == ChannelType::CHROMA ? cu.Cb() : cu.Y();

  const int ctuHeight = cs.pcv->maxCUHeight >> getComponentScaleY(compID, cs.pcv->chrFormat);
  const int cuBottomY = cuArea.y + cuArea.height;

  return cuBottomY % ctuHeight == 0;
}
#endif
#if INTRA_TMP
Position CU::getCtuXYAddr(const CodingUnit& cu)
{
	return Position((cu.blocks[to_underlying(cu.chType)].lumaPos().x >> cu.cs->pcv->maxCUWidthLog2) << cu.cs->pcv->maxCUWidthLog2, (cu.blocks[to_underlying(cu.chType)].lumaPos().y >> cu.cs->pcv->maxCUHeightLog2) << cu.cs->pcv->maxCUHeightLog2);
}
#endif

int CU::predictQP( const CodingUnit& cu, const int prevQP )
{
  const CodingStructure &cs = *cu.cs;

  const uint32_t ctuRsAddr      = getCtuAddr(cu);
  const uint32_t ctuXPosInCtus  = ctuRsAddr % cs.pcv->widthInCtus;
  const uint32_t tileColIdx     = cu.slice->getPPS()->ctuToTileCol(ctuXPosInCtus);
  const uint32_t tileXPosInCtus = cu.slice->getPPS()->getTileColumnBd(tileColIdx);
  const CompArea &area           = cu.block(cu.chType);
  if (ctuXPosInCtus == tileXPosInCtus
      && !(area.x & (cs.pcv->maxCUWidthMask >> getChannelTypeScaleX(cu.chType, cu.chromaFormat)))
      && !(area.y & (cs.pcv->maxCUHeightMask >> getChannelTypeScaleY(cu.chType, cu.chromaFormat)))
      && (cs.getCU(area.pos().offset(0, -1), cu.chType) != nullptr)
      && CU::isSameSliceAndTile(*cs.getCU(area.pos().offset(0, -1), cu.chType), cu))
  {
    return ((cs.getCU(area.pos().offset(0, -1), cu.chType))->qp);
  }
  else
  {
    const int a = (area.y & (cs.pcv->maxCUHeightMask >> getChannelTypeScaleY(cu.chType, cu.chromaFormat)))
                    ? (cs.getCU(area.pos().offset(0, -1), cu.chType))->qp
                    : prevQP;
    const int b = (area.x & (cs.pcv->maxCUWidthMask >> getChannelTypeScaleX(cu.chType, cu.chromaFormat)))
                    ? (cs.getCU(area.pos().offset(-1, 0), cu.chType))->qp
                    : prevQP;

    return ( a + b + 1 ) >> 1;
  }
}

uint32_t CU::getNumPUs( const CodingUnit& cu )
{
  uint32_t cnt = 0;
  PredictionUnit *pu = cu.firstPU;

  do
  {
    cnt++;
  } while( ( pu != cu.lastPU ) && ( pu = pu->next ) );

  return cnt;
}

void CU::addPUs( CodingUnit& cu )
{
  cu.cs->addPU( CS::getArea( *cu.cs, cu, cu.chType ), cu.chType );
}

void CU::saveMotionForHmvp(const CodingUnit &cu)
{

#if AFFINE_MERGE_CAND_EXT
  const PredictionUnit& pu = *cu.firstPU;
#if GPM_EXTENSION
  if ((cu.affine && pu.mergeType ==  MergeType::DEFAULT_N) || (cu.geoFlag && (pu.gpmAffFlag[0] || pu.gpmAffFlag[1])))
  {
#else
  if (cu.affine)
  {
    if (pu.mergeType != MergeType::DEFAULT_N)
    {
      return;
    }
#endif
    AffineMotionInfo addMi[2];
    int              addRefIdx[2];

    AffineInheritInfo addAffInherit;
    addAffInherit.basePos = cu.lumaPos();

    addAffInherit.baseMV[0] = MvField(pu.mvAffi[0][0], pu.refIdx[0]);
    addAffInherit.baseMV[1] = MvField(pu.mvAffi[1][0], pu.refIdx[1]);
    pu.getAffineMotionInfo(addMi, addRefIdx, addAffInherit.baseMV);

    cu.cs->addAffMiToLut(cu.cs->motionLut.lutAff, addMi, addRefIdx);

    addAffInherit.oneSetAffineParametersPattern0 = addMi[0].oneSetAffineParametersPattern;
    addAffInherit.oneSetAffineParametersPattern1 = addMi[1].oneSetAffineParametersPattern;
    if (addAffInherit.oneSetAffineParametersPattern0 == 0)
    {
      addAffInherit.baseMV[0].refIdx = -1;
    }
    if (addAffInherit.oneSetAffineParametersPattern1 == 0)
    {
      addAffInherit.baseMV[1].refIdx = -1;
    }
    if (addAffInherit.baseMV[0].refIdx != -1 || addAffInherit.baseMV[1].refIdx != -1)
    {
      cu.cs->addAffInheritToLut(cu.cs->motionLut.lutAffInherit, addAffInherit);
    }
    return;
  }
#endif

  if (!cu.geoFlag && !cu.affine
#if JVET_AG0098_AMVP_WITH_SBTMVP
      && !cu.firstPU->amvpSbTmvpFlag
#endif
#if !INTRA_TMP
      && !(CU::isIBC(cu) && cu.lwidth() * cu.lheight() <= 16
                                    )
#endif
  )
  {
    const PredictionUnit &pu = *cu.firstPU;

    MotionInfo mi = pu.getMotionInfo();
#if GDR_ENABLED
    mi.sourcePos   = pu.lumaPos();
    mi.sourceClean = pu.cs->isClean(mi.sourcePos, ChannelType::LUMA);
#endif
#if INTRA_OBMC
    mi.isSCC = false;
    mi.isRefSCC = false;
    mi.isRefRefSCC = false;
#endif
#if MULTI_HYP_PRED
    mi.addHypData = pu.addHypData;
#endif
#if JVET_AA0070_RRIBC
#if INTRA_TMP
    if (CU::isIBC(cu) || cu.tmpFlag)
#else
    if(CU::isIBC(cu))
#endif
    {
      mi.centerPos.x = cu.lx() + (cu.lwidth() >> 1);
      mi.centerPos.y = cu.ly() + (cu.lheight() >> 1);
    }
#endif
    mi.bcwIdx = mi.interDir == 3 ? cu.bcwIdx : BCW_DEFAULT;

    if (CU::isIBC(cu)
#if INTRA_TMP
      || cu.tmpFlag
#endif
    )
    {
#if IBC_ARMC_TM
      cu.cs->addMiToLutIbc(cu.cs->motionLut.lutIbc, mi);
#else
      cu.cs->addMiToLut(cu.cs->motionLut.lutIbc, mi);
#endif
    }
    else
    {
      const uint32_t  mask = ~0u << (pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2);
      const CompArea &area = pu.cu->Y();

      if ((((area.x + area.width) ^ area.x) & mask) != 0 && (((area.y + area.height) ^ area.y) & mask) != 0)
      {
        cu.cs->addMiToLut(cu.cs->motionLut.lut, mi);
      }
    }
  }
}

PartSplit CU::getSplitAtDepth( const CodingUnit& cu, const unsigned depth )
{
  if (depth >= cu.depth)
  {
    return CU_DONT_SPLIT;
  }

  const PartSplit cuSplitType = PartSplit( ( cu.splitSeries >> ( depth * SPLIT_DMULT ) ) & SPLIT_MASK );

  if (cuSplitType == CU_QUAD_SPLIT)
  {
    return CU_QUAD_SPLIT;
  }
  else if (cuSplitType == CU_HORZ_SPLIT)
  {
    return CU_HORZ_SPLIT;
  }
  else if (cuSplitType == CU_VERT_SPLIT)
  {
    return CU_VERT_SPLIT;
  }
  else if (cuSplitType == CU_TRIH_SPLIT)
  {
    return CU_TRIH_SPLIT;
  }
  else if (cuSplitType == CU_TRIV_SPLIT)
  {
    return CU_TRIV_SPLIT;
  }
  else
  {
    THROW("Unknown split mode");
    return CU_QUAD_SPLIT;
  }
}

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
ModeType CU::getModeTypeAtDepth( const CodingUnit& cu, const unsigned depth )
{
  ModeType modeType = ModeType( (cu.modeTypeSeries >> (depth * 3)) & 0x07 );
  CHECK( depth > cu.depth, " depth is wrong" );
  return modeType;
}
#endif
#if JVET_AG0276_NLIC
bool CU::isSecLicParaNeeded(const CodingUnit &cu)
{
  if (!cu.slice->getSPS()->getUseAffAltLM() && !cu.slice->getSPS()->getUseAltLM())
  {
    return false;
  }
  if (!isInter(cu))
  {
    return false;
  }
  if (cu.geoFlag)
  {
    return false;
  }
  if (cu.firstPU->mergeFlag && cu.firstPU->mergeType == MergeType::SUBPU_ATMVP)
  {
    return false;
  }
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    return false;
  }
#endif
  return true;
}

bool CU::isPredRefined(const CodingUnit &cu)
{
  PredictionUnit* pu = cu.firstPU;

#if INTER_LIC
  if (cu.licFlag)
  {
    return true;
  }
#endif
  if (cu.altLMFlag)
  {
    return true;
  }
#if MULTI_PASS_DMVR
  if (pu->bdmvrRefine)
  {
    return true;
  }
#endif
  if (pu->ciipFlag)
  {
    return true;
  }
#if MULTI_HYP_PRED
  if (!pu->addHypData.empty())
  {
    return true;
  }
#endif

  bool bioApplied = false;
#if MULTI_PASS_DMVR_EXTENSION
  if (pu->cu->affine)
  {
    bioApplied = PU::checkDoAffineBdofRefine(*pu);
  }
  else
  {
#endif
    if (pu->cs->sps->getBDOFEnabledFlag() && !pu->cs->picHeader->getBdofDisabledFlag())
    {
#if INTER_LIC
      if ((pu->mergeFlag && (pu->mergeType == MergeType::SUBPU_ATMVP)) || cu.licFlag)
#else
      if ((pu->mergeFlag && (pu->mergeType == MergeType::SUBPU_ATMVP)))
#endif
      {
        bioApplied = false;
      }
      else
      {
        int                  refIdx0 = pu->refIdx[REF_PIC_LIST_0];
        int                  refIdx1 = pu->refIdx[REF_PIC_LIST_1];
        const WPScalingParam *wp0 = cu.cs->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
        const WPScalingParam *wp1 = cu.cs->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);

        const bool biocheck0 = !((WPScalingParam::isWeighted(wp0) || WPScalingParam::isWeighted(wp1)) && cu.cs->slice->getSliceType() == B_SLICE);
        const bool biocheck1 = !(cu.cs->pps->getUseWP() && cu.cs->slice->getSliceType() == P_SLICE);
#if JVET_AJ0097_BDOF_LDB
        const bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(*pu) && !pu->cu->geoFlag
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
                            && PU::isMergeIndexBDOFCondition(*pu)
#endif
                            ;
#endif

        if (biocheck0 && biocheck1
#if JVET_AJ0097_BDOF_LDB
          && (PU::isBiPredFromDifferentDirEqDistPoc(*pu, refIdx0, refIdx1) || bioLDB)
#else
          && PU::isBiPredFromDifferentDirEqDistPoc(*pu, refIdx0, refIdx1)
#endif
#if !MULTI_PASS_DMVR_EXTENSION
          && (cu.Y().height >= 8)
          && (cu.Y().width >= 8)
          && ((cu.Y().height * cu.Y().width) >= 128)
#endif
          )
        {
          bioApplied = true;
        }
        if (bioApplied && pu->ciipFlag)
        {
          bioApplied = false;
        }
        if (bioApplied && cu.smvdMode)
        {
          bioApplied = false;
        }
        if (cu.cs->sps->getUseBcw() && bioApplied && cu.bcwIdx != BCW_DEFAULT)
        {
          bioApplied = false;
        }
      }
    }
#if MULTI_PASS_DMVR_EXTENSION
  }
#endif
  if (bioApplied)
  {
    return true;
  }

  return false;
}
bool CU::isAllowSecLicPara(const CodingUnit &cu)
{
  if (!cu.slice->getSPS()->getUseAltLM())
  {
    if (!cu.slice->getSPS()->getUseAffAltLM())
    {
      return false;
    }
    else
    {
      if (!cu.affine)
      {
        return false;
      }
    }
  }
  if (isTLCond(cu))
  {
    return false;
  }
  return true;
}
bool CU::isTLCond(const CodingUnit &cu)
{
  if (!cu.slice->getSPS()->getUseAltLM() && !cu.slice->getSPS()->getUseAffAltLM())
  {
    return false;
  }
  if (cu.slice->getTLayer() >= 5)
  {
    return true;
  }
  else
  {
    return false;
  }
}
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
TemplateType CU::deriveTimdRefType( int iCurX, int iCurY, uint32_t uiCurWidth, uint32_t uiCurHeight, int iTemplateWidth, int iTemplateHeight, int& iRefX, int& iRefY, uint32_t& uiRefWidth, uint32_t& uiRefHeight )
{
  if(iCurX == 0 && iCurY == 0)
  {
    return TemplateType::NO_NEIGHBOR;
  }

  TemplateType eTempType = TemplateType::NO_NEIGHBOR;
  iRefX = iRefY = -1;
  if(iCurX > 0 && iCurY > 0)
  {
    iRefX       = iCurX - iTemplateWidth;
    iRefY       = iCurY - iTemplateHeight;
    uiRefWidth  = uiCurWidth + iTemplateWidth;
    uiRefHeight = uiCurHeight + iTemplateHeight;
    eTempType   = TemplateType::LEFT_ABOVE_NEIGHBOR;
  }
  else if(iCurX == 0 && iCurY > 0)
  {
    iRefX       = iCurX;
    iRefY       = iCurY - iTemplateHeight;
    uiRefWidth  = uiCurWidth;
    uiRefHeight = uiCurHeight;
    eTempType   = TemplateType::ABOVE_NEIGHBOR;
  }
  else if(iCurX > 0 && iCurY == 0)
  {
    iRefX       = iCurX - iTemplateWidth;
    iRefY       = iCurY;
    uiRefWidth  = uiCurWidth;
    uiRefHeight = uiCurHeight;
    eTempType   = TemplateType::LEFT_NEIGHBOR;
  }
  else
  {
    CHECK( true, "Wrong case" );
  }
  return eTempType;
}
#endif

PUTraverser CU::traversePUs( CodingUnit& cu )
{
  return PUTraverser( cu.firstPU, cu.lastPU->next );
}

TUTraverser CU::traverseTUs( CodingUnit& cu )
{
  return TUTraverser( cu.firstTU, cu.lastTU->next );
}

cPUTraverser CU::traversePUs( const CodingUnit& cu )
{
  return cPUTraverser( cu.firstPU, cu.lastPU->next );
}

cTUTraverser CU::traverseTUs( const CodingUnit& cu )
{
  return cTUTraverser( cu.firstTU, cu.lastTU->next );
}
#if INTER_CCCM
bool CU::interCccmSearchAllowed(const CodingUnit& cu)
{
  if (!cu.cs->slice->getSPS()->getUseInterCccm())
  {
    return false;
  }
  if (cu.predMode != MODE_INTER && cu.predMode != MODE_IBC)
  {
    return false;
  }
  if (cu.blocks[COMPONENT_Cb].area() < 16)
  {
    return false;
  }
  if (!cu.firstTU->blocks[COMPONENT_Cb].valid())
  {
    return false;
  }
  if (!cu.firstTU->blocks[COMPONENT_Cr].valid())
  {
    return false;
  }
  return true;
}
#endif

int CU::getNumNonMPMs(const CodingUnit &cu)
{
#if JVET_AK0059_MDIP
  if (cu.cs->sps->getUseMdip() && (cu.cs->sps->getUseDimd() || (!cu.cs->sps->getUseDimd() && CU::allowMdip(cu))))
  {
    return CU::allowMdip(cu) ? NUM_NON_MPM_MODES : NUM_NON_MPM_MODES + MDIP_NUM;
  }
  else
#endif
  {
    return  NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES;
  }
}
#if INTRA_OBMC
bool CU::isIntraObmcAllowed(const CodingUnit &cu)
{
#if INTRA_TMP
  bool allow = cu.tmpFlag || cu.predMode == MODE_IBC;
#else
  bool allow = cu.predMode == MODE_IBC;
#endif
#if JVET_AA0070_RRIBC
  allow &= cu.rribcFlipType == 0;
#endif
#if JVET_AC0112_IBC_CIIP
  allow &= !cu.firstPU->ibcCiipFlag;
#endif
#if JVET_AC0112_IBC_GPM
  allow &= !cu.firstPU->ibcGpmFlag;
#endif
  return allow;
}
#endif

// PU tools
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
#if JVET_AH0055_INTRA_TMP_ARBVP
bool PU::CheckBvAvailable(std::vector<Mv>& pBv, Mv curBv)
#else
bool CheckBvAvailable(std::vector<Mv>& pBv, Mv curBv)
#endif
{
  for (int i = 0; i < pBv.size(); i++)
  {
    if (pBv[i] == curBv)
    {
      return 1;
    }
  }
  return 0;
}

void getNeighBv(const PredictionUnit& puOrg, const PredictionUnit* pu, std::vector<Mv>& pBv
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  , std::vector<Mv>& pSgpmMvs
#endif
)
{
  if (!pu || ((pu->cu->predMode != MODE_IBC) && (!pu->cu->tmpFlag)))
  {
    return;
  }
  if (pu && pu->cu->predMode == MODE_IBC)
  {
    if (PU::validItmpBv(puOrg, pu->bv.hor, pu->bv.ver))
    {
#if JVET_AH0055_INTRA_TMP_ARBVP
      if (!PU::CheckBvAvailable(pBv, pu->bv))
#else
      if (!CheckBvAvailable(pBv, pu->bv))
#endif
      {
        pBv.push_back(pu->bv);
      }
    }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    if (PU::validIBCItmpMv(puOrg, pu->mv[0], SGPM_TEMPLATE_SIZE))
    {
#if JVET_AH0055_INTRA_TMP_ARBVP
      if (!PU::CheckBvAvailable(pSgpmMvs, pu->mv[0]))
#else
      if (!CheckBvAvailable(pSgpmMvs, pu->mv[0]))
#endif
      {
        pSgpmMvs.push_back(pu->mv[0]);
      }
    }
#endif

    if (pu->interDir == 3)
    {
      Mv bv(pu->mv[REF_PIC_LIST_1]);
      bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
      if (PU::validItmpBv(puOrg, bv.hor, bv.ver))
      {
#if JVET_AH0055_INTRA_TMP_ARBVP
        if (!PU::CheckBvAvailable(pBv, bv))
#else
        if (!CheckBvAvailable(pBv, bv))
#endif
        {
          pBv.push_back(bv);
        }
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      if (PU::validIBCItmpMv(puOrg, pu->mv[1], SGPM_TEMPLATE_SIZE))
      {
#if JVET_AH0055_INTRA_TMP_ARBVP
        if (!PU::CheckBvAvailable(pSgpmMvs, pu->mv[1]))
#else
        if (!CheckBvAvailable(pSgpmMvs, pu->mv[1]))
#endif
        {
          pSgpmMvs.push_back(pu->mv[1]);
        }
      }
#endif
    }

    return;
  }

  if (pu && pu->cu->tmpFlag)
  {
    if (PU::validItmpBv(puOrg, pu->bv.hor, pu->bv.ver))
    {
#if JVET_AH0055_INTRA_TMP_ARBVP
      if (!PU::CheckBvAvailable(pBv, pu->bv))
#else
      if (!CheckBvAvailable(pBv, pu->bv))
#endif
      {
        pBv.push_back(pu->bv);
      }
    }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    if (PU::validIBCItmpMv(puOrg, pu->mv[0], SGPM_TEMPLATE_SIZE))
    {
#if JVET_AH0055_INTRA_TMP_ARBVP
      if (!PU::CheckBvAvailable(pSgpmMvs, pu->mv[0]))
#else
      if (!CheckBvAvailable(pSgpmMvs, pu->mv[0]))
#endif
      {
        pSgpmMvs.push_back(pu->mv[0]);
      }
    }
#endif

    if (pu->cu->tmpIdx > 0
#if JVET_AG0136_INTRA_TMP_LIC
      && !pu->cu->tmpLicFlag
#endif
      )
    {
      Mv bv(pu->cu->tmpXdisp, pu->cu->tmpYdisp);

      if (PU::validItmpBv(puOrg, bv.hor, bv.ver))
      {
#if JVET_AH0055_INTRA_TMP_ARBVP
        if (!PU::CheckBvAvailable(pBv, bv))
#else
        if (!CheckBvAvailable(pBv, bv))
#endif
        {
          pBv.push_back(bv);
        }
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      bv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
      if (PU::validIBCItmpMv(puOrg, bv, SGPM_TEMPLATE_SIZE))
      {
#if JVET_AH0055_INTRA_TMP_ARBVP
        if (!PU::CheckBvAvailable(pSgpmMvs, bv))
#else
        if (!CheckBvAvailable(pSgpmMvs, bv))
#endif
        {
          pSgpmMvs.push_back(bv);
        }
      }
#endif
    }
    return;
  }
}

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void PU::getSparseArBvMergeCandidate(const PredictionUnit& pu, std::vector<Mv>& pBvs, static_vector<TempLibFast, MTMP_NUM_SPARSE> &sparseMtmpCandList)
{
  const int numMrgMArbvp = static_cast<int>(pBvs.size());
  const int totalNum = numMrgMArbvp + NUM_TMP_ARBVP_S;
  int       end = (int)sparseMtmpCandList.size();
  Position  posCand[5] = { pu.Y().center(), pu.Y().topLeft(), pu.Y().topRight(), pu.Y().bottomLeft(), pu.Y().bottomRight() };
  int       offsetX = 0, offsetY = 0;
  Mv        cMv, arbv, arbv2, bv;

  for (int mergeIndex = 0; mergeIndex < end && pBvs.size() < totalNum; mergeIndex++)
  {
    offsetX = sparseMtmpCandList[mergeIndex].m_pX;
    offsetY = sparseMtmpCandList[mergeIndex].m_pY;
    cMv = Mv(offsetX, offsetY);

    for (int n = 0; n < 5 && pBvs.size() < totalNum; n++)
    {
      const PredictionUnit* puCascaded = pu.cs->getPURestricted(posCand[n].offset(offsetX, offsetY), pu, pu.chType);
      if (!puCascaded || ((puCascaded->cu->predMode != MODE_IBC) && (!puCascaded->cu->tmpFlag)))
      {
        continue;
      }

      arbv = cMv + puCascaded->bv;
      if (PU::validItmpBv(pu, arbv.hor, arbv.ver))
      {
        if (!PU::CheckBvAvailable(pBvs, arbv))
        {
          pBvs.push_back(arbv);
          if (pBvs.size() >= totalNum)
          {
            break;
          }
        }
      }
      if (PU::validItmpBv(pu, puCascaded->bv.hor, puCascaded->bv.ver))
      {
        if (!PU::CheckBvAvailable(pBvs, puCascaded->bv))
        {
          pBvs.push_back(puCascaded->bv);
          if (pBvs.size() >= totalNum)
          {
            break;
          }
        }
      }
      if ((puCascaded->cu->predMode == MODE_IBC && puCascaded->interDir == 3) || (puCascaded->cu->tmpFlag && puCascaded->cu->tmpIdx > 0
#if JVET_AG0136_INTRA_TMP_LIC
        && !puCascaded->cu->tmpLicFlag
#endif
        ))
      {
        if (puCascaded->cu->predMode == MODE_IBC)
        {
          bv = puCascaded->mv[REF_PIC_LIST_1];
          bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
        }
        else
        {
          bv = Mv(puCascaded->cu->tmpXdisp, puCascaded->cu->tmpYdisp);
        }
        arbv2 = cMv + bv;
        if (PU::validItmpBv(pu, arbv2.hor, arbv2.ver))
        {
          if (!PU::CheckBvAvailable(pBvs, arbv2))
          {
            pBvs.push_back(arbv2);
            if (pBvs.size() >= totalNum)
            {
              break;
            }
          }
        }
        if (PU::validItmpBv(pu, bv.hor, bv.ver))
        {
          if (!PU::CheckBvAvailable(pBvs, bv))
          {
            pBvs.push_back(bv);

            if (pBvs.size() >= totalNum)
            {
              break;
            }
          }
        }
      }
    }
  }
  return;
}
#endif

int PU::getItmpMergeCandidate(const PredictionUnit& pu, std::vector<Mv>& pBvs
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  , std::vector<Mv>& pSgpmMvs
#endif
)
{
  const CompArea area = pu.Y();
  const Position topLeft = area.topLeft();
  const ChannelType ch = pu.chType;

#if JVET_AH0200_INTRA_TMP_BV_REORDER
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, pu.Y().height - 1), pu, ch)), pBvs, pSgpmMvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(pu.Y().width - 1, -1), pu, ch)), pBvs, pSgpmMvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, -1), pu, ch)), pBvs, pSgpmMvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(pu.Y().width, -1), pu, ch)), pBvs, pSgpmMvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, pu.Y().height), pu, ch)), pBvs, pSgpmMvs);
#else
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, pu.Y().height - 1), pu, ch)), pBvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(pu.Y().width - 1, -1), pu, ch)), pBvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, -1), pu, ch)), pBvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(pu.Y().width, -1), pu, ch)), pBvs);
  getNeighBv(pu, (pu.cs->getPURestricted(topLeft.offset(-1, pu.Y().height), pu, ch)), pBvs);
#endif

  int offsetX = 0;
  int offsetY = 0;
  const int numNACandidate[4] = { 3, 5, 5, 5 };
  const int idxMap[4][5] = { { 0, 1, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 } };
  for (int iDistanceIndex = 0; iDistanceIndex < NADISTANCE_LEVEL; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex]; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = pu.Y().width + iNADistanceHor - 1; offsetY = -iNADistanceVer - 1; break;
      case 2:offsetX = pu.Y().width >> 1;   offsetY = -iNADistanceVer - 1;    break;
      case 3:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height >> 1; break;
      case 4:offsetX = -iNADistanceHor - 1; offsetY = -iNADistanceVer - 1;    break;
      default: printf("error!"); exit(0); break;
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      getNeighBv(pu, pu.cs->getPURestricted(topLeft.offset(offsetX, offsetY), pu, ch), pBvs, pSgpmMvs);
#else
      getNeighBv(pu, pu.cs->getPURestricted(topLeft.offset(offsetX, offsetY), pu, ch), pBvs);
#endif
    }
  }

  return (int)pBvs.size();
}

bool PU::checkValidIntraTmpMergeCand(const PredictionUnit& pu, Mv Bv)
{
  return validItmpBv(pu, Bv.hor, Bv.ver);
}

bool PU::validItmpBv(const PredictionUnit& pu, int tmpXdisp, int tmpYdisp)
{
  const int x = pu.lx();
  const int y = pu.ly();
  const int w = pu.lwidth();
  const int h = pu.lheight();
  const Position p1(x + tmpXdisp + w - 1, y + tmpYdisp + h - 1);
  if (!pu.cs->isDecomp(p1, ChannelType::LUMA))
  {
    return 0;
  }
  const Position p2(x + tmpXdisp - TMP_TEMPLATE_SIZE, y + tmpYdisp - TMP_TEMPLATE_SIZE);
  if (!pu.cs->isDecomp(p2, ChannelType::LUMA))
  {
    return 0;
  }
  return 1;
}

#if JVET_AH0200_INTRA_TMP_BV_REORDER
bool PU::validIBCItmpMv(const PredictionUnit& pu, Mv curMv, int templateSize)
{
  const int x = pu.lx();
  const int y = pu.ly();
  const int w = pu.lwidth();
  const int h = pu.lheight();

  int xLumaBv = (curMv.hor >> MV_FRACTIONAL_BITS_INTERNAL);
  int yLumaBv = (curMv.ver >> MV_FRACTIONAL_BITS_INTERNAL);

  const Position p1(x + xLumaBv + w - 1, y + yLumaBv + h - 1);
  if (!pu.cs->isDecomp(p1, ChannelType::LUMA))
  {
    return 0;
  }
  const Position p2(x + xLumaBv - templateSize, y + yLumaBv - templateSize);
  if (!pu.cs->isDecomp(p2, ChannelType::LUMA))
  {
    return 0;
  }

  return 1;
}
#endif
#endif

#if PDP
bool PU::determinePDPTemp(const PredictionUnit& pu)
{
  int      iCurX           = pu.lx();
  int      iCurY           = pu.ly();
  bool     pdpRefAvailable = false;

  if (iCurX >= MPM_SORT_TEMPLATE_SIZE && iCurY >= MPM_SORT_TEMPLATE_SIZE && pu.cu->cs->sps->getUsePDP())
  {
    const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );

    if (sizeIdx >= 0 && g_pdpFilters[0][sizeIdx])
    {
      int numMRLLeft  = g_sizeData[sizeIdx][5];
      int numMRLTop   = g_sizeData[sizeIdx][6];
      pdpRefAvailable = iCurX >= numMRLLeft && iCurY >= numMRLTop;
    }
  }
  return pdpRefAvailable;
}
#endif
#if JVET_AD0085_MPM_SORTING
bool PU::allowMPMSorted(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseMpmSorting())
  {
    return false;
  }

  const Area area = pu.Y();

#if TMRL
  if ((pu.cs->slice->getSliceType() == I_SLICE && area.width * area.height > 128) || (area.width * area.height > 1024))
#else
  if ((pu.cs->slice->getSliceType() == I_SLICE && area.width * area.height > 32) || (area.width * area.height > 1024))
#endif
  {
    return false;
  }
  return true;
}
#endif

#if SECONDARY_MPM
int PU::getIntraMPMs(const PredictionUnit &pu, uint8_t* mpm, uint8_t* nonMpm
#if PDP
                     , const bool& enableNonSortPDP
                     , const bool& mpmSort
#endif
#if JVET_AD0085_MPM_SORTING || PDP
                     , IntraPrediction* pIntraPred
#endif

)
#else
int PU::getIntraMPMs(const PredictionUnit &pu, unsigned* mpm)
#endif
{
#if JVET_AL0125_IMPROVEMENT_ON_MPM
  bool planarDisable = false;
#if PDP
  if (pu.cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(*pu.cu)&& enableNonSortPDP)
#else
  if (pu.cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(*pu.cu))
#endif
  {
    planarDisable = true;
  }
#endif
#if PDP
  bool pdpRefAvailable = false;

  if (pIntraPred != nullptr && enableNonSortPDP)
  {
    pdpRefAvailable = determinePDPTemp(pu);
  }
#endif
#if TMRL && SECONDARY_MPM
  int numCand = 0;
#if PDP
#if JVET_AL0125_IMPROVEMENT_ON_MPM
  if ( !(pdpRefAvailable || planarDisable) ) 
#else 
  if (!pdpRefAvailable)
#endif
  {
    mpm[numCand++] = PLANAR_IDX;
  }
#else 
  mpm[numCand++] = PLANAR_IDX;
#endif
#if JVET_AD0085_MPM_SORTING
#if PDP
  int maxCand = 0;
#if JVET_AL0125_IMPROVEMENT_ON_MPM
  if( planarDisable || pdpRefAvailable )
  {
    maxCand = pIntraPred && mpmSort ? NUM_PRIMARY_MOST_PROBABLE_MODES + 2 : NUM_MOST_PROBABLE_MODES;
  }
  else
  {
    maxCand = pIntraPred && mpmSort ? NUM_PRIMARY_MOST_PROBABLE_MODES + 1 : NUM_MOST_PROBABLE_MODES - 1;
  }
#else 
  if (pdpRefAvailable)
  {
    maxCand = pIntraPred && mpmSort ? NUM_PRIMARY_MOST_PROBABLE_MODES + 2 : NUM_MOST_PROBABLE_MODES;
  }
  else
  {
    maxCand = pIntraPred && mpmSort ? NUM_PRIMARY_MOST_PROBABLE_MODES + 1 : NUM_MOST_PROBABLE_MODES - 1;
  }
#endif
#else
  int maxCand = pIntraPred ? NUM_PRIMARY_MOST_PROBABLE_MODES + 1 : NUM_MOST_PROBABLE_MODES - 1;
#endif
#else
  int maxCand = NUM_MOST_PROBABLE_MODES - 1;
#endif
  numCand += getSpatialIpm(
 #if JVET_AL0125_IMPROVEMENT_ON_MPM
      planarDisable,
#endif   
      pu,
#if PDP
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      planarDisable || pdpRefAvailable ? mpm : mpm + 1,
#else 
      pdpRefAvailable ? mpm : mpm + 1,
#endif
#else    
      mpm + 1,
#endif   
    maxCand
    , false
#if PDP
    , pdpRefAvailable
    , mpmSort
#endif
#if JVET_AD0085_MPM_SORTING || PDP
    , pIntraPred
#endif
  );
  if (!pu.cs->pcv->isEncoder && (pu.mpmFlag && pu.intraPredIdx < numCand))
  {
    return numCand;
  }

  fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
#if PDP
  mpmSort,
#else
  false,    
#endif
  planarDisable,
#endif
    pu, mpm, NUM_MOST_PROBABLE_MODES, numCand
#if PDP
  , false, pdpRefAvailable
#endif
  );
#if JVET_AD0085_MPM_SORTING
  if (!pu.cs->pcv->isEncoder && (pu.mpmFlag || pu.secondMpmFlag))
  {
    return numCand;
  }
#endif
  if (nonMpm != nullptr)
  {
    fillNonMPMList(mpm, nonMpm
#if PDP
                 , pu, pdpRefAvailable
#elif JVET_AK0059_MDIP
                 , pu
#endif
    );
  }
#if PDP
  if (pu.cs->pcv->isEncoder && enableNonSortPDP)
  {
    for (int i = 0; i < NUM_MOST_PROBABLE_MODES; i++)
    {
      auto mode                              = mpm[i];
      pIntraPred->m_mpmIncludedPdpMode[mode] = true;
      CHECK(mode < PLANAR_IDX || mode >= NUM_LUMA_MODE, "");
    }
  }
#endif
  return numCand;
#else
#if SECONDARY_MPM
  bool includedMode[NUM_INTRA_MODE];
  memset(includedMode, false, sizeof(includedMode));
#if JVET_AK0059_MDIP
  int numNonMpmMdip = NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES;
  if(pu.cu->isModeExcluded && pu.cs->sps->getUseMdip() && (pu.cs->sps->getUseDimd() || (!pu.cs->sps->getUseDimd() && CU::allowMdip(*pu.cu))))
  {
    numNonMpmMdip = CU::allowMdip(*pu.cu) ? NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES - MDIP_NUM - EXCLUDING_MODE_NUM : NUM_NON_MPM_MODES;
  }
  if (CU::allowMdip(*pu.cu) && pu.cs->sps->getUseMdip() && pu.cu->isModeExcluded)
  {
    includedMode[pu.cu->mdipMode] = true;
    for (int i = 0; i < EXCLUDING_MODE_NUM; i++)
    {
      CHECK(pu.cu->excludingMode[i] == pu.cu->mdipMode, "MDIP mode should never be in the list of excluded modes");
      includedMode[pu.cu->excludingMode[i]] = true;
    }
  }
#endif

  int numValidMPM = 0;
  mpm[numValidMPM++] = PLANAR_IDX;
  includedMode[PLANAR_IDX] = true;
#endif

  const int numMPMs = NUM_MOST_PROBABLE_MODES;

#if TIMD || SGPM
  auto getMpmIntraDirLuma = [](const PredictionUnit &pu) -> uint32_t
  {
    int puIntraDir = PU::getIntraDirLuma(pu);
#if SGPM
    if (pu.cu->sgpmFlag)
    {
#if RSGPM
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      puIntraDir = PU::isRegressionSgpm(pu) ? pu.cu->sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir]].angleIdx];
#else
      puIntraDir = PU::isRegressionSgpm(pu) ? pu.cu->sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir].angleIdx];
#endif
#else
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      puIntraDir = g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir]].angleIdx];
#else
      puIntraDir = g_geoAngle2IntraAng[g_geoParams[pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir].angleIdx];
#endif
#endif
    }
#endif
#if TIMD
    CHECKD(pu.cu->timdFlag &&  pu.cu->timdMrg && puIntraDir != pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[0],
        "MPM construction should use the primary mode of neighbouring TIMD CUs");
    CHECKD(pu.cu->timdFlag && !pu.cu->timdMrg && puIntraDir != pu.cu->timdInfo.modes[0],
        "MPM construction should use the primary mode of neighbouring TIMD CUs");
#endif
    return puIntraDir;
  };
#endif
  {
    int numCand      = -1;
#if !SECONDARY_MPM
    int leftIntraDir = PLANAR_IDX, aboveIntraDir = PLANAR_IDX;
#endif

    const CompArea& area  = pu.block(getFirstComponentOfChannel(ChannelType::LUMA));
    const Position posRT = area.topRight();
    const Position posLB = area.bottomLeft();

    // Get intra direction of left PU
#if SECONDARY_MPM
    const PredictionUnit *puLeft = (pu.lheight() >= pu.lwidth())
      ? pu.cs->getPURestricted(posRT.offset(0, -1), pu, ChannelType::LUMA)
      : pu.cs->getPURestricted(posLB.offset(-1, 0), pu, ChannelType::LUMA);
#else
    const PredictionUnit* puLeft = pu.cs->getPURestricted(posLB.offset(-1, 0), pu, ChannelType::LUMA);
#endif
    if (puLeft && CU::isIntra(*puLeft->cu))
    {
#if SECONDARY_MPM
#if TIMD || SGPM
      mpm[numValidMPM] = getMpmIntraDirLuma(*puLeft);
#else
      mpm[numValidMPM] = PU::getIntraDirLuma(*puLeft);
#endif
      if( !includedMode[mpm[numValidMPM]] )
      {
        includedMode[mpm[numValidMPM++]] = true;
      }
#else
#if TIMD || SGPM
      leftIntraDir = getMpmIntraDirLuma( *puLeft );
#else
      leftIntraDir = PU::getIntraDirLuma( *puLeft );
#endif
#endif
    }

    // Get intra direction of above PU
#if SECONDARY_MPM
    const PredictionUnit *puAbove = (pu.lheight() >= pu.lwidth())
                                      ? pu.cs->getPURestricted(posLB.offset(-1, 0), pu, ChannelType::LUMA)
                                      : pu.cs->getPURestricted(posRT.offset(0, -1), pu, ChannelType::LUMA);
#else
    const PredictionUnit* puAbove = pu.cs->getPURestricted(posRT.offset(0, -1), pu, ChannelType::LUMA);
#endif
    if (puAbove && CU::isIntra(*puAbove->cu) && CU::isSameCtu(*pu.cu, *puAbove->cu))
    {
#if SECONDARY_MPM
#if TIMD || SGPM
      mpm[numValidMPM] = getMpmIntraDirLuma(*puAbove);
#else
      mpm[numValidMPM] = PU::getIntraDirLuma(*puAbove);
#endif
      if( !includedMode[mpm[numValidMPM]] )
      {
        includedMode[mpm[numValidMPM++]] = true;
      }
#else
#if TIMD || SGPM
      aboveIntraDir = getMpmIntraDirLuma( *puAbove );
#else
      aboveIntraDir = PU::getIntraDirLuma( *puAbove );
#endif
#endif
    }

#if SECONDARY_MPM
    // Get intra direction of below-left PU
    const PredictionUnit* puBelowLeft = pu.cs->getPURestricted(posLB.offset(-1, 1), pu, ChannelType::LUMA);
    if (puBelowLeft && CU::isIntra(*puBelowLeft->cu))
    {
#if TIMD || SGPM
      mpm[numValidMPM] = getMpmIntraDirLuma(*puBelowLeft);
#else
      mpm[numValidMPM] = PU::getIntraDirLuma(*puBelowLeft);
#endif
      if( !includedMode[mpm[numValidMPM]] )
      {
        includedMode[mpm[numValidMPM++]] = true;
      }
    }

    // Get intra direction of above-right PU
    const PredictionUnit* puAboveRight = pu.cs->getPURestricted(posRT.offset(1, -1), pu, ChannelType::LUMA);
    if (puAboveRight && CU::isIntra(*puAboveRight->cu) && CU::isSameCtu(*pu.cu, *puAboveRight->cu))
    {
#if TIMD || SGPM
      mpm[numValidMPM] = getMpmIntraDirLuma(*puAboveRight);
#else
      mpm[numValidMPM] = PU::getIntraDirLuma(*puAboveRight);
#endif
      if( !includedMode[mpm[numValidMPM]] )
      {
        includedMode[mpm[numValidMPM++]] = true;
      }
    }

    // Get intra direction of above-left PU
    const Position posTL = area.topLeft();
    const PredictionUnit* puAboveLeft = pu.cs->getPURestricted(posTL.offset(-1, -1), pu, ChannelType::LUMA);
    if (puAboveLeft && CU::isIntra(*puAboveLeft->cu) && CU::isSameCtu(*pu.cu, *puAboveLeft->cu))
    {
#if TIMD || SGPM
      mpm[numValidMPM] = getMpmIntraDirLuma(*puAboveLeft);
#else
      mpm[numValidMPM] = PU::getIntraDirLuma(*puAboveLeft);
#endif
      if( !includedMode[mpm[numValidMPM]] )
      {
        includedMode[mpm[numValidMPM++]] = true;
      }
    }
#endif

    CHECK(2 >= numMPMs, "Invalid number of most probable modes");

    const int offset = ( int ) NUM_LUMA_MODE - 6;
    const int mod = offset + 3;

    {
#if SECONDARY_MPM
      numCand = numValidMPM;
#else
      mpm[0] = PLANAR_IDX;
      mpm[1] = DC_IDX;
      mpm[2] = VER_IDX;
      mpm[3] = HOR_IDX;
      mpm[4] = VER_IDX - 4;
      mpm[5] = VER_IDX + 4;
#endif

#if SECONDARY_MPM
      bool checkDCEnabled = false;

      // Derived modes of mpm[1]
      if (numCand >= 2)
      {
        if (mpm[1] > DC_IDX)
        {
          for (int i = 0; i < 4 && numValidMPM < numMPMs; i++)
          {
            mpm[numValidMPM] = ((mpm[1] + offset - i) % mod) + 2;
            if( !includedMode[mpm[numValidMPM]] )
            {
              includedMode[mpm[numValidMPM++]] = true;
            }

            if( numValidMPM >= numMPMs )
            {
              break;
            }

            mpm[numValidMPM] = ((mpm[1] - 1 + i) % mod) + 2;
            if( !includedMode[mpm[numValidMPM]] )
            {
              includedMode[mpm[numValidMPM++]] = true;
            }
          }
        }
        else if( mpm[1] == DC_IDX )
        {
          checkDCEnabled = true;
        }
      }


      // Derived modes of mpm[2]
      if (numCand >= 3)
      {
        if (mpm[2] > DC_IDX)
        {
          for (int i = 0; i < 4 && numValidMPM < numMPMs; i++)
          {
            mpm[numValidMPM] = ((mpm[2] + offset - i) % mod) + 2;
            if( !includedMode[mpm[numValidMPM]] )
            {
              includedMode[mpm[numValidMPM++]] = true;
            }

            if (numValidMPM >= numMPMs)
              break;

            mpm[numValidMPM] = ((mpm[2] - 1 + i) % mod) + 2;
            if( !includedMode[mpm[numValidMPM]] )
            {
              includedMode[mpm[numValidMPM++]] = true;
            }
          }
        }
        else if( mpm[2] == DC_IDX )
        {
          checkDCEnabled = true;
        }
      }


      // Derived modes of mpm[3]
      if (checkDCEnabled && numCand >= 4 && mpm[3] > DC_IDX)
      {
        for (int i = 0; i < 3 && numValidMPM < numMPMs; i++)
        {
          mpm[numValidMPM] = ((mpm[3] + offset - i) % mod) + 2;
          if( !includedMode[mpm[numValidMPM]] )
          {
            includedMode[mpm[numValidMPM++]] = true;
          }

          if( numValidMPM >= numMPMs )
          {
            break;
          }

          mpm[numValidMPM] = ((mpm[3] - 1 + i) % mod) + 2;
          if( !includedMode[mpm[numValidMPM]] )
          {
            includedMode[mpm[numValidMPM++]] = true;
          }
        }
      }
#else
      if (leftIntraDir == aboveIntraDir)
      {
        numCand = 1;
        if (leftIntraDir > DC_IDX)
        {
          mpm[0] = PLANAR_IDX;
          mpm[1] = leftIntraDir;
          mpm[2] = ((leftIntraDir + offset) % mod) + 2;
          mpm[3] = ((leftIntraDir - 1) % mod) + 2;
          mpm[4] = ((leftIntraDir + offset - 1) % mod) + 2;
          mpm[5] = ( leftIntraDir               % mod) + 2;
        }
      }
      else //L!=A
      {
        numCand = 2;
        int  maxCandModeIdx = mpm[0] > mpm[1] ? 0 : 1;

        if ((leftIntraDir > DC_IDX) && (aboveIntraDir > DC_IDX))
        {
          mpm[0] = PLANAR_IDX;
          mpm[1] = leftIntraDir;
          mpm[2] = aboveIntraDir;
          maxCandModeIdx = mpm[1] > mpm[2] ? 1 : 2;
          int minCandModeIdx = mpm[1] > mpm[2] ? 2 : 1;
          if (mpm[maxCandModeIdx] - mpm[minCandModeIdx] == 1)
          {
            mpm[3] = ((mpm[minCandModeIdx] + offset)     % mod) + 2;
            mpm[4] = ((mpm[maxCandModeIdx] - 1)          % mod) + 2;
            mpm[5] = ((mpm[minCandModeIdx] + offset - 1) % mod) + 2;
          }
          else if (mpm[maxCandModeIdx] - mpm[minCandModeIdx] >= 62)
          {
            mpm[3] = ((mpm[minCandModeIdx] - 1)      % mod) + 2;
            mpm[4] = ((mpm[maxCandModeIdx] + offset) % mod) + 2;
            mpm[5] = ( mpm[minCandModeIdx]           % mod) + 2;
          }
          else if (mpm[maxCandModeIdx] - mpm[minCandModeIdx] == 2)
          {
            mpm[3] = ((mpm[minCandModeIdx] - 1)      % mod) + 2;
            mpm[4] = ((mpm[minCandModeIdx] + offset) % mod) + 2;
            mpm[5] = ((mpm[maxCandModeIdx] - 1)      % mod) + 2;
          }
          else
          {
            mpm[3] = ((mpm[minCandModeIdx] + offset) % mod) + 2;
            mpm[4] = ((mpm[minCandModeIdx] - 1)      % mod) + 2;
            mpm[5] = ((mpm[maxCandModeIdx] + offset) % mod) + 2;
          }
        }
        else if (leftIntraDir + aboveIntraDir >= 2)
        {
          mpm[0] = PLANAR_IDX;
          mpm[1] = (leftIntraDir < aboveIntraDir) ? aboveIntraDir : leftIntraDir;
          maxCandModeIdx = 1;
          mpm[2] = ((mpm[maxCandModeIdx] + offset)     % mod) + 2;
          mpm[3] = ((mpm[maxCandModeIdx] - 1)          % mod) + 2;
          mpm[4] = ((mpm[maxCandModeIdx] + offset - 1) % mod) + 2;
          mpm[5] = ( mpm[maxCandModeIdx]               % mod) + 2;
        }
      }
#endif


#if SECONDARY_MPM
#if JVET_AK0059_MDIP
      unsigned mpm_default[] = { DC_IDX, VER_IDX, HOR_IDX, VER_IDX - 4, VER_IDX + 4, HOR_IDX - 4, HOR_IDX + 4, VER_IDX - 8, VER_IDX + 8, HOR_IDX - 8, HOR_IDX + 8,
                            VER_IDX - 12, VER_IDX + 12, HOR_IDX - 12, HOR_IDX + 12, VER_IDX - 16, VER_IDX + 16, HOR_IDX - 16, VER_IDX - 2, VER_IDX + 2, HOR_IDX - 2,
                            HOR_IDX + 2, VER_IDX - 6, VER_IDX + 6, HOR_IDX - 6, HOR_IDX + 6, VER_IDX - 10, VER_IDX + 10, HOR_IDX - 10, HOR_IDX + 10,
                            VER_IDX - 14, VER_IDX + 14, HOR_IDX - 14, HOR_IDX + 14, VER_IDX - 1, VER_IDX + 1, HOR_IDX - 1, HOR_IDX + 1,
                            VER_IDX - 3, VER_IDX + 3, HOR_IDX - 3, HOR_IDX + 3, VER_IDX - 5, VER_IDX + 5, HOR_IDX - 5, HOR_IDX + 5,
                            VER_IDX - 7, VER_IDX + 7, HOR_IDX - 7, HOR_IDX + 7, VER_IDX - 9, VER_IDX + 9, HOR_IDX - 9, HOR_IDX + 9,
                            VER_IDX - 11, VER_IDX + 11, HOR_IDX - 11, HOR_IDX + 11, VER_IDX - 13, VER_IDX + 13, HOR_IDX - 13, HOR_IDX + 13,
                            VER_IDX - 15, VER_IDX + 15, HOR_IDX - 15, HOR_IDX + 15};
      for (int i = 0; numValidMPM < numMPMs; i++)
      {
        mpm[numValidMPM] = mpm_default[i];
        if( !includedMode[mpm[numValidMPM]] )
        {
          includedMode[mpm[numValidMPM++]] = true;
        }
      }
#else
      unsigned mpm_default[numMPMs - 1] = { DC_IDX, VER_IDX, HOR_IDX, VER_IDX - 4, VER_IDX + 4, 14, 22, 42, 58, 10, 26,
                                           38, 62, 6, 30, 34, 66, 2, 48, 52, 16 };
      for (int idx = 0; (idx < numMPMs - 1) && numValidMPM < numMPMs; idx++)
      {
        mpm[numValidMPM] = mpm_default[idx];
        if( !includedMode[mpm[numValidMPM]] )
        {
          includedMode[mpm[numValidMPM++]] = true;
        }
      }
#endif

      if (!pu.cs->pcv->isEncoder && (pu.mpmFlag || pu.secondMpmFlag))
      {
        return numCand;
      }
      int numNonMPM = 0;
      for (int idx = 0; idx < NUM_LUMA_MODE; idx++)
      {
#if RSGPM
        if (nonMpm == NULL)
        {
          break;
        }
#endif
#if JVET_AK0059_MDIP
        if (!includedMode[idx] && numNonMPM < numNonMpmMdip)
#else
        if (!includedMode[idx])
#endif
        {
          nonMpm[numNonMPM++] = idx;
        }
      }
#endif
    }
    for (int i = 0; i < numMPMs; i++)
    {
      CHECK(mpm[i] >= NUM_LUMA_MODE, "Invalid MPM");
    }
    CHECK(numCand == 0, "No candidates found");
    return numCand;
  }
#endif
}

bool PU::isMIP(const PredictionUnit &pu, const ChannelType chType)
{
  if (isLuma(chType))
  {
    // Default case if chType is omitted.
    return pu.cu->mipFlag;
  }
  else
  {
    return isDMChromaMIP(pu) && (pu.intraDir[ChannelType::CHROMA] == DM_CHROMA_IDX);
  }
}

#if INTRA_TMP
bool PU::isTmp(const PredictionUnit& pu, const ChannelType& chType)
{
  return (chType == ChannelType::LUMA && pu.cu->tmpFlag);
}
#endif

bool PU::isDMChromaMIP(const PredictionUnit &pu)
{
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  return !CS::isDualITree(*pu.cs) && (pu.chromaFormat == ChromaFormat::_444) && getCoLocatedLumaPU(pu).cu->mipFlag;
#else
  return !pu.cu->isSepTree() && (pu.chromaFormat == ChromaFormat::_444) && getCoLocatedLumaPU(pu).cu->mipFlag;
#endif
}

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void PU::ccpParamsToCclmModel(const ComponentID compId, const CcpModelCandidate& params, CclmModel& cclmModel)
{
  cclmModel.a = int(params.params[compId - 1][0]);
  cclmModel.b = int(params.params[compId - 1][1]);
  cclmModel.shift = params.shift[compId - 1];
#if MMLM
  if (params.type & CCP_TYPE_MMLM)
  {
    cclmModel.a2 = int(params.params2[compId - 1][0]);
    cclmModel.b2 = int(params.params2[compId - 1][1]);
    cclmModel.shift2 = params.shift2[compId - 1];
    cclmModel.yThres = params.yThres;
  }
#endif
}

void PU::cclmModelToCcpParams(const ComponentID compId, CcpModelCandidate& params, const CclmModel& cclmModel)
{
  params.params[compId - 1][0] = cclmModel.a;
  params.params[compId - 1][1] = cclmModel.b;
  params.shift[compId - 1] = cclmModel.shift;
#if MMLM
  params.params2[compId - 1][0] = cclmModel.a2;
  params.params2[compId - 1][1] = cclmModel.b2;
  params.shift2[compId - 1] = cclmModel.shift2;
  params.yThres = cclmModel.yThres;
#endif
}

void PU::cccmModelToCcpParams(CcpModelCandidate& params, const CccmModel cccmModelCb[2], const CccmModel cccmModelCr[2], const int yThres, const int cccmLumaOffset)
{
  std::memcpy(params.params[0], cccmModelCb[0].params.data(), sizeof(TCccmCoeff) * cccmModelCb[0].getNumParams() );
  std::memcpy(params.params[1], cccmModelCr[0].params.data(), sizeof(TCccmCoeff) * cccmModelCr[0].getNumParams() );
  params.midVal = cccmModelCb[0].midVal;
  params.bd = cccmModelCb[0].bd;
  params.lumaOffset = cccmLumaOffset;
#if MMLM
  std::memcpy(params.params2[0], cccmModelCb[1].params.data(), sizeof(TCccmCoeff) * cccmModelCb[1].getNumParams() );
  std::memcpy(params.params2[1], cccmModelCr[1].params.data(), sizeof(TCccmCoeff) * cccmModelCr[1].getNumParams() );
  params.yThres = yThres;
#endif
}

void PU::ccpParamsToCccmModel(const CcpModelCandidate& params, CccmModel cccmModelCb[2], CccmModel cccmModelCr[2])
{
  std::memcpy(&cccmModelCb[0].params[0], params.params[0], sizeof(TCccmCoeff) * cccmModelCb[0].getNumParams() );
  std::memcpy(&cccmModelCr[0].params[0], params.params[1], sizeof(TCccmCoeff) * cccmModelCr[0].getNumParams() );
  cccmModelCb[0].midVal = cccmModelCr[0].midVal = params.midVal;
  cccmModelCb[0].bd = cccmModelCr[0].bd = params.bd;
#if MMLM
  if (params.type & CCP_TYPE_MMLM)
  {
    std::memcpy(&cccmModelCb[1].params[0], params.params2[0], sizeof(TCccmCoeff) * cccmModelCb[1].getNumParams() );
    std::memcpy(&cccmModelCr[1].params[0], params.params2[1], sizeof(TCccmCoeff) * cccmModelCr[1].getNumParams() );
    cccmModelCb[1].midVal = cccmModelCr[1].midVal = params.midVal;
    cccmModelCb[1].bd = cccmModelCr[1].bd = params.bd;
  }
#endif
}
#endif

#if JVET_AD0188_CCP_MERGE
bool PU::hasIntraCcpMerge(const PredictionUnit &pu)
{
  if (!pu.cs->sps->getUseLMChroma() || !pu.cu->slice->getSPS()->getUseIntraCcpMerge())
  {
    return false;
  }

  if (pu.chromaSize().width * pu.chromaSize().height <= 16)
  {
    return false;
  }
  return true;
}

int PU::getIntraCcpCandidateList(const PredictionUnit &pu, CcpModelCandidate candList[], int selIdx
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  , CcpModelCandidate candList2[], int candNum
#endif
)
{
  int maxCandIdx = 0;
  bool    found1stCCLM = false;
  int64_t scaleCclm[2] = { 0 };
  int     shiftCclm[2] = { 3 };
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  bool isCcpMergeAdjust = pu.ccpMergeAdjustFlag;
  const int maxCandNum = isCcpMergeAdjust ? MAX_CCP_CAND_LIST_INIT_SIZE : MAX_CCP_CAND_LIST_SIZE;
#else
  const int maxCandNum = MAX_CCP_CAND_LIST_SIZE;
#endif


  int iW = pu.blocks[1].width;
  int iH = pu.blocks[1].height;

  auto tryToAddOnePU = [&](const PredictionUnit *puRef)
  {
    candList[maxCandIdx] = puRef->curCand;

    for (int j = 0; j < maxCandIdx; j++)
    {
      if (candList[maxCandIdx] == candList[j])
      {
        return false;
      }
    }
    return true;
  };


#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  auto tryToAddOneModel = [&]( const CcpModelCandidate& curCand )
    {
      candList[maxCandIdx] = curCand;

      for( int j = 0; j < maxCandIdx; j++ )
      {
        if( candList[maxCandIdx] == candList[j] )
        {
          return false;
        }
      }
      return true;
    };
#endif

  const Position posCand[5] =
  {
    pu.chromaPos().offset(-1, iH - 1),
    pu.chromaPos().offset(iW - 1, -1),
    pu.chromaPos().offset(-1, iH),
    pu.chromaPos().offset(iW, -1),
    pu.chromaPos().offset(-1, -1)
  };

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  if( isCcpMergeAdjust && candNum > 0 )
  {
    candList[maxCandIdx++] = candList2[0];
  }
#endif

  for (const Position &posLT : posCand)
  {
    const PredictionUnit* puRef = PU::getPUFromPos(pu, ChannelType::CHROMA, posLT);

    if (puRef != nullptr && puRef->curCand.type > 0)
    {

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
      if( isCcpMergeAdjust && puRef->curCand.type <= 8 )
      {
        continue;
      }
#endif

      if (!tryToAddOnePU(puRef))
      {
        continue;
      }
      if (!found1stCCLM && candList[maxCandIdx].type == CCP_TYPE_CCLM)
      {
        scaleCclm[0] = candList[maxCandIdx].params[0][0];
        shiftCclm[0] = candList[maxCandIdx].shift[0];
        scaleCclm[1] = candList[maxCandIdx].params[1][0];
        shiftCclm[1] = candList[maxCandIdx].shift[1];
        found1stCCLM = true;
      }
      maxCandIdx++;

      if( maxCandIdx == maxCandNum )
      {
        return maxCandIdx;
      }
    }
  }

  int offsetX = 0;  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.chType == ChannelType::LUMA ? pu.Y().width >> 1 : pu.Cb().width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.chType == ChannelType::LUMA ? pu.Y().height >> 1 : pu.Cb().height >> 1;

  const int horNAInterval = std::max((int)(pu.chType == ChannelType::LUMA ? pu.Y().width * 2 : pu.Cb().width * 2) >> 1, 4);
  const int verNAInterval = std::max((int)(pu.chType == ChannelType::LUMA ? pu.Y().height * 2 : pu.Cb().height * 2) >> 1, 4);
  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] =
  {
    { 0, 1, 2, 3, 4 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 }
  };

  for( int iDistanceIndex = 0; iDistanceIndex < 7 && maxCandIdx < maxCandNum; iDistanceIndex++ )
  {
    const int iNADistanceHor = horNAInterval * (iDistanceIndex + 1);
    const int iNADistanceVer = verNAInterval * (iDistanceIndex + 1);

    for( int naspIdx = 0; naspIdx < numNACandidate[iDistanceIndex] && maxCandIdx < maxCandNum; naspIdx++ )
    {
      switch (idxMap[iDistanceIndex][naspIdx])
      {
      case 0: offsetX = offsetX0 = -iNADistanceHor - 1;                  offsetY = offsetY0 = verNAInterval + iNADistanceVer - 1;  break;
      case 1: offsetX = offsetX1 = horNAInterval + iNADistanceHor - 1;  offsetY = offsetY1 = -iNADistanceVer - 1;                  break;
      case 2: offsetX = offsetX2;       offsetY = offsetY1;       break;
      case 3: offsetX = offsetX0;       offsetY = offsetY2;       break;
      case 4: offsetX = offsetX0;       offsetY = offsetY1;       break;
      case 5: offsetX = -1;             offsetY = offsetY0;       break;
      case 6: offsetX = offsetX1;       offsetY = -1;             break;
      case 7: offsetX = offsetX0 >> 1;  offsetY = offsetY0;       break;
      case 8: offsetX = offsetX1;       offsetY = offsetY1 >> 1;  break;
      default: printf("error!"); exit(0); break;
      }

      Position posLT(pu.chromaPos().x + offsetX, pu.chromaPos().y + offsetY);

      const PredictionUnit *puRef = PU::getPUFromPos(pu, ChannelType::CHROMA, posLT);

      if (puRef != nullptr && puRef->curCand.type > 0)
      {
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
        if( isCcpMergeAdjust && puRef->curCand.type <= 8 )
        {
          continue;
        }
#endif
        if (!tryToAddOnePU(puRef))
        {
          continue;
        }
        if (!found1stCCLM && candList[maxCandIdx].type == CCP_TYPE_CCLM)
        {
          scaleCclm[0] = candList[maxCandIdx].params[0][0];
          shiftCclm[0] = candList[maxCandIdx].shift[0];
          scaleCclm[1] = candList[maxCandIdx].params[1][0];
          shiftCclm[1] = candList[maxCandIdx].shift[1];
          found1stCCLM = true;
        }
        maxCandIdx++;

        if (maxCandIdx == maxCandNum )
        {
          return maxCandIdx;
        }
      }
    }
  }

  // Non-adjacent candidates round 2
  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5]        = { { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 },
                                     { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && maxCandIdx < maxCandNum; iDistanceIndex++)
  {
    const int horNADistance = horNAInterval * (iDistanceIndex + 1);
    const int verNADistance = verNAInterval * (iDistanceIndex + 1);

    for (int naspIdx = 0; naspIdx < numNACandidate2[iDistanceIndex] && maxCandIdx < maxCandNum; naspIdx++)
    {
      switch (idxMap2[iDistanceIndex][naspIdx])
      {
      case 0: offsetX = offsetX0 = -horNADistance - 1;          offsetY = offsetY2 + ((verNAInterval + verNADistance - 1 - offsetY2) >> 1); break;
      case 1: offsetX = offsetX2 + ((horNAInterval + horNADistance - 1 - offsetX2) >> 1); offsetY = offsetY0 = -verNADistance - 1; break;
      case 2: offsetX = offsetX0;                                offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3: offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1); offsetY = offsetY0; break;
      default: printf("error!"); exit(0); break;
      }

      Position posLT(pu.chromaPos().x + offsetX, pu.chromaPos().y + offsetY);

      const PredictionUnit *puRef = PU::getPUFromPos(pu, ChannelType::CHROMA, posLT);

      if (puRef != nullptr && puRef->curCand.type > 0)
      {
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
        if( isCcpMergeAdjust && puRef->curCand.type <= 8 )
        {
          continue;
        }
#endif
        if (!tryToAddOnePU(puRef))
        {
          continue;
        }
        if (!found1stCCLM && candList[maxCandIdx].type == CCP_TYPE_CCLM)
        {
          scaleCclm[0] = candList[maxCandIdx].params[0][0];
          shiftCclm[0] = candList[maxCandIdx].shift[0];
          scaleCclm[1] = candList[maxCandIdx].params[1][0];
          shiftCclm[1] = candList[maxCandIdx].shift[1];
          found1stCCLM = true;
        }
        maxCandIdx++;
        if (maxCandIdx == maxCandNum )
        {
          return maxCandIdx;
        }
      }
    }
  }

#if GDR_ENABLED
  auto tryHistCCP = [&](const static_vector<CcpModelCandidate, MAX_NUM_HCCP_CANDS>& lut)
#else
  auto tryHistCCP = [&](const LutCCP& ccpLut)
#endif
  {
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
    if (!pu.cs->slice->isIntra() && pu.cs->slice->getSeparateTreeEnabled())
    {
      return -1;
    }
#endif
#if GDR_ENABLED
    for (int idx = 0; idx < lut.size(); idx++)
    {
      CcpModelCandidate curModel;
      pu.cs->getOneModelFromCcpLut(lut, curModel, idx);
#else
    for (int idx = 0; idx < ccpLut.lutCCP.size(); idx++)
    {
      CcpModelCandidate curModel;
      pu.cs->getOneModelFromCcpLut(ccpLut.lutCCP, curModel, idx);
#endif
      candList[maxCandIdx] = curModel;

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
      if( isCcpMergeAdjust && curModel.type <= 8 )
      {
        continue;
      }
#endif

      bool duplication = false;
      for (int j = 0; j < maxCandIdx; j++)
      {
        if (candList[maxCandIdx] == candList[j])
        {
          duplication = true;
          break;
        }
      }
      if (duplication)
      {
        continue;
      }
      if (!found1stCCLM && candList[maxCandIdx].type == CCP_TYPE_CCLM)
      {
        scaleCclm[0] = candList[maxCandIdx].params[0][0];
        shiftCclm[0] = candList[maxCandIdx].shift[0];
        scaleCclm[1] = candList[maxCandIdx].params[1][0];
        shiftCclm[1] = candList[maxCandIdx].shift[1];
        found1stCCLM = true;
      }
      maxCandIdx++;
      if (maxCandIdx == maxCandNum )
      {
        return maxCandIdx;
      }
    }
    return -1;
  };

#if GDR_ENABLED
  int ret;
  if(pu.cs->isClean(pu.Y().topRight(),ChannelType::LUMA))
  {
    ret = tryHistCCP(pu.cs->ccpLut.lutCCP1);
  }
  else
  {
    ret = tryHistCCP(pu.cs->ccpLut.lutCCP0);
  }
#else
  int ret = tryHistCCP(pu.cs->ccpLut);
#endif

  if (ret != -1)
  {
    return ret;
  }

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  if( isCcpMergeAdjust && candNum > 0 && maxCandIdx < maxCandNum )
  {
    for( int i = 1; i < candNum; i++ )
    {
      const CcpModelCandidate currCCPModel = candList2[i];
      if( !tryToAddOneModel( currCCPModel ) )
      {
        continue;
      }
      maxCandIdx++;
      if( maxCandIdx == maxCandNum )
      {
        return maxCandIdx;
      }
    }
  }
  if( maxCandIdx < maxCandNum && !isCcpMergeAdjust )
#else
  if (maxCandIdx < maxCandNum )
#endif
  {
    unsigned uiInternalBitDepth = pu.cs->sps->getBitDepth(ChannelType::CHROMA);
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    const int defaultA[MAX_CCP_CAND_LIST_INIT_SIZE] = { 0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7 };
#else
    const int defaultA[MAX_CCP_CAND_LIST_SIZE] = { 0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6 };
#endif
    const int defaultB = 1 << (uiInternalBitDepth - 1);
    const int defaultShift = 3;

    for (int posIdx = 0; posIdx < maxCandNum; posIdx++)
    {
      CcpModelCandidate curModel;
      curModel.type         = CCP_TYPE_CCLM;
      curModel.params[0][0] = scaleCclm[0];
      curModel.params[0][1] = defaultB;
      curModel.shift[0]     = shiftCclm[0];
      curModel.params[1][0] = scaleCclm[1];
      curModel.params[1][1] = defaultB;
      curModel.shift[1]     = shiftCclm[1];

      if (found1stCCLM && defaultA[posIdx])
      {
        int dCb = curModel.params[0][0] > 0 ? -defaultA[posIdx] : defaultA[posIdx];
        if (curModel.shift[0] < defaultShift)
        {
          curModel.params[0][0] <<= (defaultShift - curModel.shift[0]);
          curModel.shift[0] = defaultShift;
        }
        else if (curModel.shift[0] > defaultShift)
        {
          dCb <<= (curModel.shift[0] - defaultShift);
        }
        curModel.params[0][0] += dCb;

        int dCr = curModel.params[1][0] > 0 ? -defaultA[posIdx] : defaultA[posIdx];
        if (curModel.shift[1] < defaultShift)
        {
          curModel.params[1][0] <<= (defaultShift - curModel.shift[1]);
          curModel.shift[1] = defaultShift;
        }
        else if (curModel.shift[1] > defaultShift)
        {
          dCr <<= (curModel.shift[1] - defaultShift);
        }
        curModel.params[1][0] += dCr;
      }
      else
      {
        curModel.params[0][0] = curModel.params[1][0] = defaultA[posIdx];
        curModel.shift[0] = curModel.shift[1] = defaultShift;
      }

      bool duplication = false;
      for (int j = 0; j < maxCandIdx; j++)
      {
        if (candList[j] == curModel)
        {
          duplication = true;
          break;
        }
      }
      if (duplication)
      {
        continue;
      }
      candList[maxCandIdx] = curModel;
      if (selIdx == maxCandIdx)
      {
        return maxCandIdx + 1;
      }
      maxCandIdx++;
      if (maxCandIdx == maxCandNum )
      {
        return maxCandIdx;
      }
    }
  }

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  CHECK( ( !isCcpMergeAdjust && maxCandIdx > MAX_CCP_CAND_LIST_SIZE ) || ( isCcpMergeAdjust && maxCandIdx > MAX_CCP_CAND_LIST_INIT_SIZE ), "Invlid number of non-adj CCCM candidates" );
#else
  CHECK(maxCandIdx > MAX_CCP_CAND_LIST_SIZE, "Invlid number of non-adj CCCM candidates");
#endif
  return maxCandIdx;
}

void CU::saveModelsInHCCP(const CodingUnit &cu)
{
  if (cu.chromaFormat == ChromaFormat::_400 || (CS::isDualITree(*cu.cs) && cu.chType == ChannelType::LUMA) || !CU::isIntra(cu))
  {
    return;
  }

  const PredictionUnit &pu = *cu.firstPU;
  CodingStructure      &cs = *cu.cs;

  if (PU::isLMCMode(pu.intraDir[ChannelType::CHROMA]) && pu.curCand.type != CCP_TYPE_NONE)
  {
#if GDR_ENABLED
    if (pu.cs->isClean(pu.Y().topRight(),ChannelType::LUMA))
    {
      cs.addCcpToLut(cs.ccpLut.lutCCP1, pu.curCand, -1);
    }

    cs.addCcpToLut(cs.ccpLut.lutCCP0, pu.curCand, -1);
#else
    cs.addCcpToLut(cs.ccpLut.lutCCP, pu.curCand, -1);
#endif
  }
}


#if JVET_AA0126_GLM
void PU::glmModelToCcpParams(const ComponentID compId, CcpModelCandidate& params, const CccmModel& glmModel, const int lumaOffset)
{
  std::memcpy(params.params[compId - 1], glmModel.params.data(), sizeof(TCccmCoeff) * GLM_NUM_PARAMS);
  params.midVal = glmModel.midVal;
  params.bd = glmModel.bd;
  params.lumaOffset = lumaOffset;
}

void PU::ccpParamsToGlmModel(const ComponentID compId, const CcpModelCandidate& params, CccmModel& glmModel)
{
  std::memcpy(&glmModel.params[0], params.params[compId - 1], sizeof(TCccmCoeff) * GLM_NUM_PARAMS);
  glmModel.midVal = params.midVal;
  glmModel.bd = params.bd;
}
#endif
int PU::getMeanValue(int sum, int div)
{
  int sign = 1;
  if (sum < 0 )
  {
    sum  = -sum;
    sign = -1;
  }
  int divTable[16] = { 0, 7, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0 };
  int x            = floorLog2(div);
  int normNum1     = (div << 4 >> x) & 15;
  int v            = divTable[normNum1] | 8;
  x += (normNum1 != 0);
  int shift  = 13 - x;
  int retVal = 0;
  if (shift < 0)
  {
    shift   = -shift;
    int add = (1 << (shift - 1));
    retVal  = (sum * v + add) >> shift;
  }
  else
  {
    retVal = (sum * v) << shift;
  }
  return sign * (retVal >> 16);
}
#endif

#if SGPM
bool PU::isSgpm(const PredictionUnit& pu, const ChannelType& chType)
{
  if (chType == ChannelType::LUMA)
  {
    // Default case if chType is omitted.
    return pu.cu->sgpmFlag;
  }
  else
  {
    return false;
  }
}

void PU::getSgpmIntraMPMs(const PredictionUnit& pu, uint8_t* mpm, uint8_t splitDir, uint8_t shape)
{
  bool includedMode[NUM_LUMA_MODE];
  memset(includedMode, false, sizeof(includedMode));

  int numValidMPM = 0;
#if TIMD || DIMD
  CodingUnit* cu = pu.cu;
#endif
#if TIMD
  if (PU::sgpmUsesTIMD(pu))
  {
    if (includedMode[MAP131TO67(cu->timdInfo.mHorVer[0])] == false && cu->timdInfo.mHorVer[0] > DC_IDX)
    {
      mpm[numValidMPM] = MAP131TO67(cu->timdInfo.mHorVer[0]);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }

    if (includedMode[MAP131TO67(cu->timdInfo.mHorVer[1])] == false && cu->timdInfo.mHorVer[1] > DC_IDX)
    {
      mpm[numValidMPM] = MAP131TO67(cu->timdInfo.mHorVer[1]);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }
#endif

  mpm[numValidMPM] = g_geoAngle2IntraAng[g_geoParams[splitDir].angleIdx];
  if (!includedMode[mpm[numValidMPM]])
  {
    includedMode[mpm[numValidMPM++]] = true;
    if (numValidMPM == SGPM_NUM_MPM)
    {
      return;
    }
  }

#if DIMD
  if (cu->slice->getSPS()->getUseDimd())
  {
    if (cu->dimdInfo.dimdModes[0] != -1)
    {
      mpm[numValidMPM] = cu->dimdInfo.dimdModes[0];
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }
#endif

  const CompArea& area = pu.block(COMPONENT_Y);
  const Position  posA = area.topRight().offset(0, -1);
  const Position  posAR = area.topRight().offset(1, -1);
  const Position  posL = area.bottomLeft().offset(-1, 0);
  const Position  posBL = area.bottomLeft().offset(-1, 1);
  const Position  posAL = area.topLeft().offset(-1, -1);

  if (shape == GEO_TM_SHAPE_L || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puLeft = pu.cs->getPURestricted(posL, pu, ChannelType::LUMA);
    if (puLeft && CU::isIntra(*puLeft->cu))
    {
      int mode = PU::getIntraDirLuma(*puLeft);

      mpm[numValidMPM] = mode;
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_A || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puAbove = pu.cs->getPURestricted(posA, pu, ChannelType::LUMA);
    if (puAbove && CU::isIntra(*puAbove->cu))
    {
      int mode = PU::getIntraDirLuma(*puAbove);

      mpm[numValidMPM] = mode;
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_L || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puBelowLeft = pu.cs->getPURestricted(posBL, pu, ChannelType::LUMA);
    if (puBelowLeft && CU::isIntra(*puBelowLeft->cu))
    {
      int mode = PU::getIntraDirLuma(*puBelowLeft);

      mpm[numValidMPM] = mode;
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_A || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puAboveRight = pu.cs->getPURestricted(posAR, pu, ChannelType::LUMA);
    if (puAboveRight && CU::isIntra(*puAboveRight->cu))
    {
      int mode = PU::getIntraDirLuma(*puAboveRight);

      mpm[numValidMPM] = mode;
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }

  {
    const PredictionUnit* puAboveLeft = pu.cs->getPURestricted(posAL, pu, ChannelType::LUMA);
    if (puAboveLeft && CU::isIntra(*puAboveLeft->cu))
    {
      int mode = PU::getIntraDirLuma(*puAboveLeft);

      mpm[numValidMPM] = mode;
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == SGPM_NUM_MPM)
        {
          return;
        }
      }
    }
  }

  mpm[numValidMPM] = (mpm[0] > DIA_IDX) ? (mpm[0] - 32) : (mpm[0] + 32);
  if (!includedMode[mpm[numValidMPM]])
  {
    includedMode[mpm[numValidMPM++]] = true;
    if (numValidMPM == SGPM_NUM_MPM)
    {
      return;
    }
  }
  mpm[numValidMPM] = PLANAR_IDX;
}

bool PU::sgpmUsesTIMD(const PredictionUnit &pu)
{
#if TIMD
  return PU::isTimdApplicable(pu)
#if RSGPM
      && !PU::isRegressionSgpm(pu)
#endif
#else
  return false;
#endif
  ;
}

#if RSGPM
bool PU::isRegressionSgpm(const PredictionUnit& pu)
{
  return (pu.cu->sgpmFlag && isRegressionSgpmAllow(pu) && pu.cu->sgpmIdx < RSGPM_CAND_NUM);
}
bool PU::isRegressionSgpmAllow(const PredictionUnit& pu)
{
  return (pu.lwidth() > 4 && pu.lheight() > 4);
}
#endif
#endif

// Returns the *conventional* intra mode corresponding with the given PU.
// If the PU is not coded using a conventional intra mode, returns a best-effort
// approximation of a conventional intra mode with similar texture direction.
uint32_t PU::getIntraDirLuma(const PredictionUnit& pu
#if SGPM
                           , const int partIdx
#endif
#if TIMD || TMRL
                           , const bool extPrecision
#endif
#if JVET_AH0136_CHROMA_REORDERING
                           , const bool isChroma
#endif
)
{
  const auto impl = [](const PredictionUnit& pu
#if SGPM
                     , const int partIdx
#endif
#if TIMD || TMRL
                     , const bool extPrecision
#endif
#if JVET_AH0136_CHROMA_REORDERING && JVET_AJ0249_NEURAL_NETWORK_BASED
                     , const bool isChroma
#endif
  ) -> uint32_t
  {
#if SGPM
    uint32_t mode = partIdx ? pu.intraDir1[ChannelType::LUMA] : pu.intraDir[ChannelType::LUMA];
#if JVET_AG0152_SGPM_ITMP_IBC
    if ((partIdx && pu.cu->sgpmFlag && pu.cu->sgpmList[pu.cu->sgpmIdx].mode1 >= SGPM_BV_START_IDX) || (!partIdx &&pu.cu->sgpmFlag && pu.cu->sgpmList[pu.cu->sgpmIdx].mode0 >= SGPM_BV_START_IDX))
    {
      mode = PLANAR_IDX;
    }
#endif
#else
    uint32_t mode = pu.intraDir[ChannelType::LUMA];
#endif

#if JVET_AH0136_CHROMA_REORDERING && JVET_AJ0249_NEURAL_NETWORK_BASED
    if (isChroma && mode == PNN_IDX)
    {
      return pu.cu->indicesRepresentationPnn[COMPONENT_Y][0];
    }
#endif

    if (isMIP(pu)
#if INTRA_TMP
     || isTmp(pu)
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
     || mode == PNN_IDX
#endif
    )
    {
      return PLANAR_IDX;
    }
#if EIP
    else if (isEIP(pu))
    {
      return PLANAR_IDX;
    }
#endif

#if TIMD || TMRL
    // Convert precision
    bool inputExtPrecision = false;
#if TIMD
    inputExtPrecision |= pu.cu->timdFlag;
#endif
#if TMRL
    inputExtPrecision |= pu.cu->tmrlFlag;
#endif

    if (!extPrecision && inputExtPrecision)
    {
      mode = MAP131TO67(mode);
    }
    else if (extPrecision && !inputExtPrecision)
    {
      mode = MAP67TO131(mode);
    }
#endif

    return mode;
  };

  const uint32_t dir = impl(pu
#if SGPM
                          , partIdx
#endif
#if TIMD || TMRL
                          , extPrecision
#endif
#if JVET_AH0136_CHROMA_REORDERING && JVET_AJ0249_NEURAL_NETWORK_BASED
                          , isChroma
#endif
  );
  // Check the output is in [0..66] if not extended precision,
  // or in [0..130] if extended precision.
#if TIMD || TMRL
  CHECKD(dir > (extPrecision ? EXT_VDIA_IDX : VDIA_IDX),
         "Invalid return value from PU::getIntraDirLuma");
#else
  CHECKD(dir > VDIA_IDX,
         "Invalid return value from PU::getIntraDirLuma");
#endif
  return dir;
}

void PU::getIntraChromaCandModes( const PredictionUnit &pu, unsigned modeList[NUM_CHROMA_MODE] )
{
#if JVET_AH0136_CHROMA_REORDERING
  if (pu.cs->sps->getUseChromaReordering() && CS::isDualITree(*pu.cs) && pu.cs->slice->isIntra())
  {
    modeList[0] = LM_CHROMA_IDX;
    modeList[1] = MDLM_L_IDX;
    modeList[2] = MDLM_T_IDX;
    int idx = 3;
#if MMLM
    modeList[idx++] = MMLM_CHROMA_IDX;
    modeList[idx++] = MMLM_L_IDX;
    modeList[idx++] = MMLM_T_IDX;
#endif
    int8_t* chromaList = pu.cu->chromaList;
    modeList[idx++] = *chromaList++;
    modeList[idx++] = *chromaList++;
    modeList[idx++] = *chromaList++;
    modeList[idx++] = *chromaList++;
    modeList[idx++] = *chromaList++;
#if DIMD
    modeList[idx++] = *chromaList++;
#endif
    return;
  }
#endif
  modeList[0] = PLANAR_IDX;
  modeList[1] = VER_IDX;
  modeList[2] = HOR_IDX;
  modeList[3] = DC_IDX;
  modeList[4] = LM_CHROMA_IDX;
  modeList[5] = MDLM_L_IDX;
  modeList[6] = MDLM_T_IDX;
  int idx = 7;
#if MMLM
  modeList[idx++] = MMLM_CHROMA_IDX;
  modeList[idx++] = MMLM_L_IDX;
  modeList[idx++] = MMLM_T_IDX;
#endif
#if DIMD
  if (pu.cu->slice->getSPS()->getUseDimd())
  {
    modeList[idx++] = DIMD_CHROMA_IDX;
  }
#endif
  modeList[idx++] = DM_CHROMA_IDX;

  // If Direct Mode is MIP, mode cannot be already in the list.
  if (isDMChromaMIP(pu))
  {
    return;
  }

#if JVET_AJ0249_NEURAL_NETWORK_BASED
  uint32_t lumaMode = getCoLocatedIntraLumaMode(pu);
  if (lumaMode == PNN_IDX)
  {
#if JVET_AH0136_CHROMA_REORDERING
    lumaMode = PU::getCoLocatedIdxRepresentationPnn(pu);
#else
    lumaMode = PLANAR_IDX;// PU::getCoLocatedIdxRepresentationPnn(pu);
#endif
  }
#else
  const uint32_t lumaMode = getCoLocatedIntraLumaMode(pu);
#endif
  for (int i = 0; i < 4; i++)
  {
    if (lumaMode == modeList[i])
    {
      modeList[i] = VDIA_IDX;
      break;
    }
  }
}

bool PU::isLMCMode(unsigned mode)
{
#if MMLM
  return (mode >= LM_CHROMA_IDX && mode <= MMLM_T_IDX);
#else
  return (mode >= LM_CHROMA_IDX && mode <= MDLM_T_IDX);
#endif
}

#if MMLM
bool PU::isMultiModeLM(unsigned mode)
{
  return (mode == MMLM_CHROMA_IDX || mode == MMLM_L_IDX || mode == MMLM_T_IDX);
}
#endif
#if JVET_Z0050_CCLM_SLOPE
bool PU::hasCclmDeltaFlag(const PredictionUnit &pu, const int mode)
{
  int  chrMode = mode < 0 ? pu.intraDir[ChannelType::CHROMA] : mode;
#if MMLM
  bool hasDeltaFlag = chrMode == LM_CHROMA_IDX || chrMode == MMLM_CHROMA_IDX;
#else
  bool hasDeltaFlag = chrMode == LM_CHROMA_IDX;
#endif
  hasDeltaFlag &= pu.Cb().width * pu.Cb().height >= 128;
#if JVET_AA0126_GLM
  hasDeltaFlag &= !pu.glmIdc;
#endif

  return hasDeltaFlag;
}
#endif
#if JVET_AA0126_GLM
bool PU::hasGlmFlag(const PredictionUnit &pu, const int mode)
{
  int  chrMode = mode < 0 ? pu.intraDir[ChannelType::CHROMA] : mode;
  bool hasGlmFlag = chrMode == LM_CHROMA_IDX || chrMode == MDLM_L_IDX;
#if INTRA_CHROMA_CCCM
  hasGlmFlag &= !pu.cccmFlag;
#endif
  hasGlmFlag &= pu.cu->chromaFormat == ChromaFormat::_420; // GLM shall be disabled for non-4:2:0 format
  hasGlmFlag &= pu.cs->sps->getUseGlm();

  return hasGlmFlag;
}
#endif

bool PU::isLMCModeEnabled(const PredictionUnit &pu, unsigned mode)
{
#if CCLM_LATENCY_RESTRICTION_RMV
  if ( pu.cs->sps->getUseLMChroma() )
#else
  if ( pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed() )
#endif
  {
    return true;
  }
  return false;
}

#if CONVO_CROSS_COMP_MODEL
void PU::getCccmRefLineNum(const PredictionUnit& pu, const Area area, int& th, int& tv)
{
  th = area.x < CCCM_WINDOW_SIZE ? area.x : CCCM_WINDOW_SIZE;
  tv = area.y < CCCM_WINDOW_SIZE ? area.y : CCCM_WINDOW_SIZE;

  if( CCCM_REF_LINES_ABOVE_CTU )
  {
    int ctuHeight  = pu.cs->sps->getMaxCUHeight() >> getComponentScaleY(COMPONENT_Cb, pu.chromaFormat);
    int borderDist = area.y % ctuHeight;
    int tvMax      = borderDist + CCCM_REF_LINES_ABOVE_CTU;

    tv = tv > tvMax ? tvMax : tv;
  }
}
#endif

#if INTRA_CHROMA_CCCM
bool PU::cccmSingleModeAvail(const PredictionUnit& pu, int intraMode)
{
  if ( pu.cs->sps->getUseCccm() == 0 )
  {    
    return false;
  }
  else if( ( pu.cs->sps->getUseCccm() == 1 ) && ( pu.cccmNoSubFlag == 1 )  )
  {    
    return false;
  }

  const Area area = pu.blocks[COMPONENT_Cb];
  bool modeIsOk   = (intraMode == LM_CHROMA_IDX) || (intraMode == MDLM_L_IDX) || (intraMode == MDLM_T_IDX);
  modeIsOk        = modeIsOk && ( area.width * area.height >= CCCM_MIN_PU_SIZE );
#if CCLM_LATENCY_RESTRICTION_RMV
  modeIsOk       &= pu.cs->sps->getUseLMChroma();
#else
  modeIsOk       &= pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed();
#endif

  return modeIsOk && (area.x > 0 || area.y > 0);
}

bool PU::cccmMultiModeAvail(const PredictionUnit& pu, int intraMode)
{
  if ( pu.cs->sps->getUseCccm() == 0 )
  {    
    return false;
  }
  else if( ( pu.cs->sps->getUseCccm() == 1 ) && ( pu.cccmNoSubFlag == 1 )  )
  {    
    return false;
  }

#if MMLM
  const Area area = pu.blocks[COMPONENT_Cb];
  bool modeIsOk   = (intraMode == MMLM_CHROMA_IDX) || (intraMode == MMLM_L_IDX) || (intraMode == MMLM_T_IDX);
  modeIsOk        = modeIsOk && ( area.width * area.height >= CCCM_MIN_PU_SIZE );
#if CCLM_LATENCY_RESTRICTION_RMV
  modeIsOk       &= pu.cs->sps->getUseLMChroma();
#else
  modeIsOk       &= pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed();
#endif

  int th, tv;
  PU::getCccmRefLineNum(pu, area, th, tv);
  int nsamples;
  bool nSampleCheck;
  if (intraMode == MMLM_CHROMA_IDX)
  {
    nsamples = ((area.width + th) * (area.height + tv) - (area.area()));
    nSampleCheck = (nsamples >= 64);
  }
  else if (intraMode == MMLM_L_IDX)
  {
    nsamples = th * area.height;
    nSampleCheck = (nsamples >= 192);
  }
  else
  {
    nsamples = tv * area.width;
    nSampleCheck = (nsamples >= 192);
  }
  return modeIsOk && nSampleCheck;
#else
  return false;
#endif
}
#endif

#if JVET_AD0120_LBCCP
bool PU::isMultiModel(int intraMode)
{
#if MMLM
  if (intraMode == MMLM_CHROMA_IDX )
  {
    return true;
  }
#endif
  return false;
}

bool PU::hasLbccpFlag(const PredictionUnit &pu, int intraMode)
{
  if (pu.glmIdc)
  {
    return false;
  }
#if JVET_Z0050_CCLM_SLOPE
  if (pu.cclmOffsets.isActive())
  {
    return false;
  }
#endif
  return isMultiModel(intraMode);
}
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
bool PU::hasDecoderDerivedCCP(const PredictionUnit &pu)
{
  if (pu.chromaSize().width * pu.chromaSize().height <= 16)
  {
    return false;
  }

  const Area area = pu.blocks[COMPONENT_Cb];

  return (area.x > 0 || area.y > 0);
}
#endif

int PU::getLMSymbolList(const PredictionUnit &pu, int *modeList)
{
  int idx = 0;

  modeList[idx++] = LM_CHROMA_IDX;
#if MMLM
  modeList[idx++] = MMLM_CHROMA_IDX;
#endif
  modeList[idx++] = MDLM_L_IDX;
  modeList[idx++] = MDLM_T_IDX;
#if MMLM
  modeList[idx++] = MMLM_L_IDX;
  modeList[idx++] = MMLM_T_IDX;
#endif
  return idx;
}

uint32_t PU::getFinalIntraMode(const PredictionUnit & pu, const ChannelType & chType
#if SGPM
                             , const int partIdx
#endif
)
{
#if SGPM
  if (partIdx)
  {
    uint32_t uiIntraMode = pu.intraDir[chType];
    if (isLuma(chType))
    {
      uiIntraMode = pu.intraDir1[chType];
    }

    if (uiIntraMode == DM_CHROMA_IDX && !isLuma(chType))
    {
      uiIntraMode = getCoLocatedIntraLumaMode(pu, 1);
    }
    if (pu.chromaFormat == ChromaFormat::_422 && !isLuma(chType)
      && uiIntraMode < NUM_LUMA_MODE)   // map directional, planar and dc
    {
      uiIntraMode = g_chroma422IntraAngleMappingTable[uiIntraMode];
    }
    return uiIntraMode;
  }
#endif
  uint32_t intraMode = pu.intraDir[chType];

  if (intraMode == DM_CHROMA_IDX && !isLuma(chType))
  {
    intraMode = getCoLocatedIntraLumaMode(pu);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (intraMode == PNN_IDX)
    {
#if JVET_AH0136_CHROMA_REORDERING
      intraMode = PU::getCoLocatedIdxRepresentationPnn(pu);
#else
      intraMode = PLANAR_IDX;// PU::getCoLocatedIdxRepresentationPnn(pu);
#endif
    }
#endif
  }
  if (pu.chromaFormat == ChromaFormat::_422 && !isLuma(chType)
      && intraMode < NUM_LUMA_MODE)   // map directional, planar and dc
  {
    intraMode = g_chroma422IntraAngleMappingTable[intraMode];
  }
#if DIMD
  if (intraMode == DIMD_CHROMA_IDX && !isLuma(chType))
  {
    intraMode = pu.cu->dimdChromaMode;
  }
#endif
  return intraMode;
}

#if JVET_AH0136_CHROMA_REORDERING || JVET_AD0188_CCP_MERGE
const PredictionUnit *PU::getPUFromPos(const PredictionUnit &pu, const ChannelType &chType, const Position &refPos)
{
  const CodingStructure &cs = *pu.cs;

  if (!cs.isDecomp(refPos, chType))
  {
    return nullptr;
  }

  return cs.getPURestricted(refPos, pu, chType);
}
#endif

const PredictionUnit &PU::getCoLocatedLumaPU(const PredictionUnit &pu)
{
  Position topLeftPos = pu.block(pu.chType).lumaPos();

  Position refPos =
    topLeftPos.offset(pu.block(pu.chType).lumaSize().width >> 1, pu.block(pu.chType).lumaSize().height >> 1);

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const PredictionUnit& lumaPU = CS::isDualITree(*pu.cs) ? *pu.cs->picture->cs->getPU(refPos, ChannelType::LUMA)
                                                    : *pu.cs->getPU(topLeftPos, ChannelType::LUMA);
#else
  const PredictionUnit &lumaPU = pu.cu->isSepTree() ? *pu.cs->picture->cs->getPU(refPos, ChannelType::LUMA)
                                                    : *pu.cs->getPU(topLeftPos, ChannelType::LUMA);
#endif

  return lumaPU;
}

#if SGPM
uint32_t PU::getCoLocatedIntraLumaMode(const PredictionUnit& pu, const int partIdx)
#else
uint32_t PU::getCoLocatedIntraLumaMode(const PredictionUnit& pu)
#endif
{
  const auto& lumaPU = PU::getCoLocatedLumaPU(pu);
#if EIP
  if(lumaPU.cu->eipFlag)
  {
    return lumaPU.cu->eipModel.eipDimdMode;
  }
#endif
  // Note: Don't use PU::getIntraDirLuma here as we resolve some blocks to conventional intra dirs
  // differently for chroma than for luma, e.g. for IntraNN blocks where we use
  // getCoLocatedIdxRepresentationPnn.
#if SGPM
  int mode = partIdx ? lumaPU.intraDir1[ChannelType::LUMA] : lumaPU.intraDir[ChannelType::LUMA];
#if JVET_AG0152_SGPM_ITMP_IBC
  if (partIdx)
  {
    if (lumaPU.cu->sgpmFlag && lumaPU.cu->sgpmList[lumaPU.cu->sgpmIdx].mode1 >= SGPM_BV_START_IDX)
    {
      mode = 0;
    }
  }
  else
  {
    if (lumaPU.cu->sgpmFlag && lumaPU.cu->sgpmList[lumaPU.cu->sgpmIdx].mode0 >= SGPM_BV_START_IDX)
    {
      mode = 0;
    }
  }
#endif
#else
  int mode = lumaPU.intraDir[ChannelType::LUMA];
#endif

  if (PU::isMIP(lumaPU)
#if INTRA_TMP
   || PU::isTmp(lumaPU)
#endif
  )
  {
    mode = PLANAR_IDX;
  }

#if TIMD
  if (lumaPU.cu->timdFlag)
  {
    if (lumaPU.cu->timdMrg)
    {
      CHECKD(mode != lumaPU.cu->timdMrgList[lumaPU.cu->timdMrg - 1].modes[0],
             "Chroma IPM derivation should use the primary mode of colocated TIMD CUs");
    }
    else
    {
      CHECKD(mode != lumaPU.cu->timdInfo.modes[0],
             "Chroma IPM derivation should use the primary mode of colocated TIMD CUs");
    }
    mode = MAP131TO67(mode);
  }
#endif
#if TMRL
  if (lumaPU.cu->tmrlFlag)
  {
    mode = MAP131TO67(mode);
  }
#endif
  return mode;
}
#if JVET_AJ0249_NEURAL_NETWORK_BASED
bool isAllowedMultiple(const SizeType width, const SizeType height)
{
  return !((height == 4 && width == 4) || (height == 8 && width == 4) || (height == 4 && width == 8));
}
#endif

#if JVET_AK0059_MDIP
void buildExcludingMode(CodingUnit& cu, int *histogram, bool *includedMode)
{
  const int maxCands = EXCLUDING_MODE_NUM;

  uint8_t excludingModeCandidates[REMOVAL_NUM] =
  {
    3,   65,  5,   63,  7,   61,  9,   59,
    11,  57,  13,  55,  15,  53,  17,  51,
    19,  49,  21,  47,  23,  45,  25,  43,
    27,  41,  29,  39,  31,  37,  33,  35,
  };

  int idx = 0;
  int avgAmp = 0;
  for (int i = 0; idx < maxCands && i < REMOVAL_NUM; i++)
  {
    cu.excludingMode[idx] = excludingModeCandidates[i];

    if (!includedMode[cu.excludingMode[idx]] && histogram[cu.excludingMode[idx]] == 0 && histogram[cu.excludingMode[idx] + 1] == 0)
    {
      includedMode[cu.excludingMode[idx++]] = true;
    }
  }
  if (idx == maxCands)
  {
    return;
  }

  for (int mode = 2; mode < NUM_LUMA_MODE; ++mode)
  {
    avgAmp += histogram[mode];
  }
  avgAmp = avgAmp / 65;

  int it = 3;
  if (idx <= (maxCands>>1))
  {
    it = 2;
  }
  else if (idx <= maxCands)
  {
    it = 1;
  }

  for ( ; it >= 0; --it)
  {
    int threshold = (avgAmp >> it);
    for (int i = 0; idx < maxCands && i < REMOVAL_NUM; i++)
    {
      cu.excludingMode[idx] = excludingModeCandidates[i];

      if (!includedMode[cu.excludingMode[idx]] && histogram[cu.excludingMode[idx]] <= threshold && histogram[cu.excludingMode[idx] + 1] <= threshold)
      {
        includedMode[cu.excludingMode[idx++]] = true;
      }
    }
  }

  for (int i = 0; idx < maxCands; i++)
  {
    cu.excludingMode[idx] = excludingModeCandidates[i];
    if(!includedMode[cu.excludingMode[idx]])
    {
      includedMode[cu.excludingMode[idx++]] = true;
    }
  }
}
#endif

#if TIMD
bool PU::isTimdApplicable(const PredictionUnit &pu)
{
  const CodingUnit& cu  = *pu.cu;
  const SPS&        sps = *cu.slice->getSPS();

  return sps.getUseTimd()
      && isLuma(cu.chType)
      && (cu.lwidth() * cu.lheight() <= 1024
          || cu.slice->getSliceType() != I_SLICE);
}

int PU::canTimdMergeImplicitDst7(const TransformUnit &tu)
{
  if(!CS::isDualITree(*tu.cs))
  {
    return 0;
  }
  const int minTuSizeDst7 = 4;
  const int maxTuSizeDst7 = 16;
  const int compID = COMPONENT_Y;
  int  width = tu.blocks[compID].width;
  int  height = tu.blocks[compID].height;
  bool widthDstOk = width >= minTuSizeDst7 && width <= maxTuSizeDst7;
  bool heightDstOk = height >= minTuSizeDst7 && height <= maxTuSizeDst7;
  /*
  * 0: no
  * 1: only ver
  * 2: only hor
  * 3: both hor and ver
  */
  return (2 * widthDstOk + heightDstOk);
}

bool PU::canTimdMerge(const PredictionUnit &pu)
{
  if (!PU::isTimdApplicable(pu))
  {
    return false;
  }

  if (!pu.cu->cs->sps->getUseTimdMrg())
  {
    return false;
  }
  if (pu.Y().area() <= 16)
  {
    return false;
  }
  if (!CU::checkAvailBlocks(*pu.cu))
  {
    return false;
  }
  return true;
}
#endif


#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
bool PU::hasCcpMergeAdjustFlag( const PredictionUnit& pu )
{
  if( pu.cs->sps->getMaxNumCcpMergeAdjustCand() <= 0 )
  {
    return false;
  }
  if( !pu.chromaPos().x && !pu.chromaPos().y )
  {
    return false;
  }
  return true;
}
#endif

#if JVET_AJ0249_NEURAL_NETWORK_BASED
uint32_t PU::getCoLocatedIdxRepresentationPnn(const PredictionUnit& pu)
{
  const PredictionUnit& lumaPU = PU::getCoLocatedLumaPU(pu);
  return (lumaPU.cu)->indicesRepresentationPnn[COMPONENT_Y][0];
}
#endif

int PU::getWideAngle( const TransformUnit &tu, const uint32_t dirMode, const ComponentID compID )
{
  //This function returns a wide angle index taking into account that the values 0 and 1 are reserved
  //for Planar and DC respectively, as defined in the Spec. Text.
  if( dirMode < 2 )
  {
    return ( int ) dirMode;
  }

  const CompArea  &area = tu.blocks[compID];
  int              width        = area.width;
  int              height       = area.height;
  int              modeShift[ ] = { 0, 6, 10, 12, 14, 15 };
  int              deltaSize    = abs( floorLog2( width ) - floorLog2( height ) );
  int              predMode     = dirMode;

  if( width > height && dirMode < 2 + modeShift[ deltaSize ] )
  {
    predMode += ( VDIA_IDX - 1 );
  }
  else if( height > width && predMode > VDIA_IDX - modeShift[ deltaSize ] )
  {
    predMode -= ( VDIA_IDX + 1 );
  }

  return predMode;
}
#if INTER_LIC
bool PU::isOppositeLIC(const PredictionUnit &pu)
{
  return pu.mergeOppositeLic || pu.affineOppositeLic;
}

bool PU::hasOppositeLICFlag(const PredictionUnit &pu)
{
  if (pu.cu->slice->getUseLIC() && pu.cs->slice->getTLayer() < 5)
  {
    int blkArea = pu.lumaSize().area();
    if (pu.cs->sps->getUseAffMergeOppositeLic() && pu.cu->affine)
    {
      return blkArea > 64 && blkArea < 8192;
    }
    else if (pu.cs->sps->getUseMergeOppositeLic())
    {
      return blkArea >= 32 && blkArea < 16384;
    }
  }
  return false;
}
#endif
bool PU::addMergeHmvpCand(const CodingStructure &cs, MergeCtx &mrgCtx, const int &mrgCandIdx,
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
                        , const uint32_t mvdSimilarityThresh
)
{
  const Slice &slice = *cs.slice;

#if IBC_ARMC_TM
  const auto &lut = cs.motionLut.lut;
#else
  const auto &lut = ibcFlag ? cs.motionLut.lutIbc : cs.motionLut.lut;
#endif

  const int numAvailCandInLut = (int) lut.size();
#if !IBC_ARMC_TM && JVET_AA0070_RRIBC
  int cPosCurX = pu.lx() + (pu.lwidth() >> 1);
  int cPosCurY = pu.ly() + (pu.lheight() >> 1);
  int thW = (pu.lwidth() >> 1) * 3;
  int thH = (pu.lheight() >> 1) * 3;
#endif
#if !IBC_ARMC_TM && IBC_LIST_MODIFY
  int compareNum = cnt;
#endif
#if !IBC_ARMC_TM && JVET_AA0070_RRIBC
  int cPosCurX = pu.lx() + (pu.lwidth() >> 1);
  int cPosCurY = pu.ly() + (pu.lheight() >> 1);
  int thW      = (pu.lwidth() >> 1) * 3;
  int thH      = (pu.lheight() >> 1) * 3;
#endif

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || cs.picture->gdrParam.verBoundary == -1);

  bool  vbOnCtuBoundary = true;
  if (isEncodeGdrClean)
  {
    vbOnCtuBoundary = (pu.cs->picture->gdrParam.verBoundary == -1) || (pu.cs->picture->gdrParam.verBoundary % pu.cs->sps->getMaxCUWidth() == 0);
    allCandSolidInAbove = allCandSolidInAbove && vbOnCtuBoundary;
  }
#endif
  for (int mrgIdx = 0; mrgIdx < numAvailCandInLut; mrgIdx++)
  {
#if !IBC_ARMC_TM && JVET_AA0070_RRIBC
    MotionInfo miNeighbor = lut[numAvailCandInLut - 1 - mrgIdx];
#else
    const MotionInfo &miNeighbor = lut[numAvailCandInLut - 1 - mrgIdx];
#endif
#if !IBC_ARMC_TM && JVET_AA0070_RRIBC
    if (ibcFlag)
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      miNeighbor.useAltHpelIf = pu.mergeFlag ? miNeighbor.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
      Position cPos(miNeighbor.centerPos.x, miNeighbor.centerPos.y);
      if (pu.mergeFlag || ((abs(cPosCurX - (int) cPos.x) <= thW) && (abs(cPosCurY - (int) cPos.y) <= thH)))
      {
        rribcAdjustMotion(pu, &cPos, miNeighbor);
      }
    }
#endif
#if GDR_ENABLED
    Position sourcePos = Position(0, 0);
    if (isEncodeGdrClean)
    {
      sourcePos = miNeighbor.sourcePos;
    }
#endif

#if AMVP_MERGE_MODE
    bool isValidAmMode = checkIsValidMergeMvCand(pu, miNeighbor.refIdx);
    if (isValidAmMode &&
#if IBC_ARMC_TM
      (mrgIdx > 1
#else
      (mrgIdx > 1 || ((mrgIdx > 0 || !isGt4x4) && ibcFlag)
#endif
        || ((!isAvailableA1 || miLeft != miNeighbor) && (!isAvailableB1 || miAbove != miNeighbor)))
      )
#else
#if IBC_ARMC_TM
    if (mrgIdx > 1
#else
    if (mrgIdx > 1 || ((mrgIdx > 0 || !isGt4x4) && ibcFlag)
#endif
      || ((!isAvailableA1 || miLeft != miNeighbor) && (!isAvailableB1 || miAbove != miNeighbor)))
#endif
    {
#if !IBC_ARMC_TM && (IBC_LIST_MODIFY || IBC_ARMC_TM)
      if (!ibcFlag || checkIsIBCCandidateValid(pu, miNeighbor))
      {
#endif
      mrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
#if IBC_ARMC_TM
      mrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
#else
      mrgCtx.useAltHpelIf[cnt] = !ibcFlag && miNeighbor.useAltHpelIf;
#endif
      mrgCtx.bcwIdx[cnt] = miNeighbor.interDir == 3 ? miNeighbor.bcwIdx : BCW_DEFAULT;  
#if JVET_AA0070_RRIBC
      mrgCtx.rribcFlipTypes[cnt]     = 0;
#endif
#if !IBC_ARMC_TM
      if (ibcFlag)
      {
#if JVET_AA0070_RRIBC
        mrgCtx.rribcFlipTypes[cnt]   = miNeighbor.rribcFlipType;
#endif
#if INTER_LIC
        CHECK(mrgCtx.licFlags[cnt], "addMergeHMVPCand: LIC is not used with IBC mode")
#endif
      }
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
      mrgCtx.ibcLicFlags       [cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miNeighbor.useIbcLic;
#else
      mrgCtx.ibcLicFlags       [cnt] = miNeighbor.useIbcLic;
#endif
#endif

#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
      mrgCtx.ibcLicFlags       [cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miNeighbor.useIbcLic;
#else
      mrgCtx.ibcLicFlags       [cnt] = miNeighbor.useIbcLic;
#endif
#endif
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt] = miNeighbor.addHypData;
#endif
#if INTER_LIC
      mrgCtx.licFlags[cnt] = miNeighbor.usesLIC;
#endif

      for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
      {
        if (l != REF_PIC_LIST_0 && !slice.isInterB())
        {
          continue;
        }
        mrgCtx.mvFieldNeighbours[cnt][l].setMvField(miNeighbor.mv[l], miNeighbor.refIdx[l]);

#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          // note : cannot guarantee the order/value in the lut if any of the lut is in dirty area
          mrgCtx.mvPos[cnt][l]   = sourcePos;
          mrgCtx.mvSolid[cnt][l] = allCandSolidInAbove & vbOnCtuBoundary;
          mrgCtx.mvValid[cnt][l] = cs.isClean(pu.Y().bottomRight(), miNeighbor.mv[l], l, miNeighbor.refIdx[l]);
          allCandSolidInAbove &= vbOnCtuBoundary;
        }
#endif
      }
#if AMVP_MERGE_MODE
#if JVET_AE0169_BIPREDICTIVE_IBC && !IBC_ARMC_TM
      if (!ibcFlag)
      {
#endif
      if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
      {
        mrgCtx.interDirNeighbours[cnt] = pu.amvpMergeModeFlag[0] ? 1 : 2;
        mrgCtx.mvFieldNeighbours[cnt][(pu.amvpMergeModeFlag[0] ? 1 : 0)].setMvField(Mv(), -1);
      }
#if JVET_AE0169_BIPREDICTIVE_IBC && !IBC_ARMC_TM
      }
#endif
#endif

#if IBC_LIST_MODIFY && !IBC_ARMC_TM
      if (ibcFlag)
      {
        if (mrgCtx.xCheckSimilarIbcMotion(cnt, mvdSimilarityThresh, compareNum))
        {
          continue;
        }
        if (!checkIsIBCCandidateValid(pu, miNeighbor))
        {
          continue;
        }
      }
      else
      {
#endif
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      if (mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
      {
#if INTER_LIC
        mrgCtx.initMrgCand(cnt);
#endif
        continue;
      }
#endif
#if IBC_LIST_MODIFY && !IBC_ARMC_TM
      }
#endif
      if (mrgCandIdx == cnt)
      {
        return true;
      }

      if (++cnt == maxNumMergeCandMin1)
      {
        break;
      }

    }
  }

  if (cnt < maxNumMergeCandMin1)
  {
    mrgCtx.useAltHpelIf[cnt] = false;
  }

  return false;
}


#if IBC_ARMC_TM
bool PU::addIbcMergeHmvpCand(const CodingStructure& cs, MergeCtx& mrgCtx, const int& mrgCandIdx, const uint32_t maxNumMergeCandMin1, int& cnt
                           , const PredictionUnit& pu
#if GDR_ENABLED
                           , bool& allCandSolidInAbove
#endif
                           , const uint32_t mvdSimilarityThresh
)
{
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
    if (!pu.cs->slice->isIntra() && pu.cs->slice->getSeparateTreeEnabled() && pu.cs->slice->getSPS()->getIBCFlagInterSlice())
    {
      return false;
    }
#endif
  const Slice& slice = *cs.slice;
  const auto& lut = cs.motionLut.lutIbc;
  const int numAvailCandInLut = (int)lut.size();

  int compareNum = cnt;

#if JVET_AA0070_RRIBC
  int cPosCurX = pu.lx() + (pu.lwidth() >> 1);
  int cPosCurY = pu.ly() + (pu.lheight() >> 1);
  int thW      = (pu.lwidth() >> 1) * 3;
  int thH      = (pu.lheight() >> 1) * 3;
#endif

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
      || cs.picture->gdrParam.verBoundary == -1);

  bool  vbOnCtuBoundary = true;
  if (isEncodeGdrClean)
  {
    vbOnCtuBoundary = (pu.cs->picture->gdrParam.verBoundary == -1) || (pu.cs->picture->gdrParam.verBoundary % pu.cs->sps->getMaxCUWidth() == 0);
    allCandSolidInAbove = allCandSolidInAbove && vbOnCtuBoundary;
  }
#endif

  for (int mrgIdx = 0; mrgIdx < numAvailCandInLut; mrgIdx++)
  {
#if JVET_AA0070_RRIBC || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    MotionInfo miNeighbor = lut[numAvailCandInLut - 1 - mrgIdx];
#else
    const MotionInfo& miNeighbor = lut[numAvailCandInLut - 1 - mrgIdx];
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miNeighbor.useAltHpelIf = pu.mergeFlag ? miNeighbor.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
    Position cPos(miNeighbor.centerPos.x, miNeighbor.centerPos.y);
    if (pu.mergeFlag || ((abs(cPosCurX - (int)cPos.x) <= thW) && (abs(cPosCurY - (int)cPos.y) <= thH)))
    {
      rribcAdjustMotion(pu, &cPos, miNeighbor);
    }
#endif

#if GDR_ENABLED
    Position sourcePos = Position(0, 0);
    if (isEncodeGdrClean)
    {
      sourcePos = miNeighbor.sourcePos;
    }
#endif

#if IBC_LIST_MODIFY || IBC_ARMC_TM
    if (!checkIsIBCCandidateValid(pu, miNeighbor))
    {
      continue;
    }
#endif
    mrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
#if JVET_AA0070_RRIBC
    mrgCtx.rribcFlipTypes[cnt] = miNeighbor.rribcFlipType;
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtx.ibcLicFlags[cnt] = 
#if JVET_AA0070_RRIBC
                              mrgCtx.rribcFlipTypes[cnt] ? false :
#endif
                              miNeighbor.useIbcLic;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mrgCtx.useAltHpelIf      [cnt] = miNeighbor.useAltHpelIf;
#else
    mrgCtx.useAltHpelIf      [cnt] = false;
#endif
    mrgCtx.bcwIdx            [cnt] = miNeighbor.interDir == 3 ? miNeighbor.bcwIdx : BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags          [cnt] = miNeighbor.usesLIC;
    CHECK(mrgCtx.licFlags[cnt], "addIBCMergeHMVPCand: LIC is not used with IBC mode")
#endif

    for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
    {
      if (l != REF_PIC_LIST_0 && !slice.isInterB())
      {
        continue;
      }
      mrgCtx.mvFieldNeighbours[cnt][l].setMvField(miNeighbor.mv[l], miNeighbor.refIdx[l]);

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        // note : cannot guarantee the order/value in the lut if any of the lut is in dirty area
        mrgCtx.mvPos[cnt][l] = sourcePos;
        mrgCtx.mvSolid[cnt][l] = allCandSolidInAbove & vbOnCtuBoundary;
        mrgCtx.mvValid[cnt][l] = cs.isClean(pu.Y().bottomRight(), miNeighbor.mv[l], l, miNeighbor.refIdx[l]);
        allCandSolidInAbove &= vbOnCtuBoundary;
      }
#endif
    }

#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[cnt].clear();
#endif

    if (mrgCtx.xCheckSimilarIbcMotion(cnt, mvdSimilarityThresh, compareNum))
    {
      continue;
    }

#if IBC_LIST_MODIFY || IBC_ARMC_TM
    if (!checkIsIBCCandidateValid(pu, miNeighbor))
    {
      continue;
    }
#endif
    if (mrgCandIdx == cnt)
    {
      return true;
    }

    if (++cnt == maxNumMergeCandMin1)
    {
      break;
    }
  }

  if (cnt < maxNumMergeCandMin1)
  {
    mrgCtx.useAltHpelIf[cnt] = false;
  }

  return false;
}
#endif

#if JVET_AA0070_RRIBC
void PU::rribcAdjustMotion(const PredictionUnit &pu, const Position *cPos, MotionInfo &miNeighbor, InterPrediction* interPred)
{
#if JVET_AA0061_IBC_MBVD
  if (pu.ibcMbvdMergeFlag)
  {
    return;
  }
#endif

  if (miNeighbor.isIBCmot && miNeighbor.rribcFlipType && (pu.mergeFlag || (!pu.mergeFlag && (pu.cu->rribcFlipType == miNeighbor.rribcFlipType))))
  {
    int curCPosX = pu.lx() + (pu.lwidth() >> 1);
    int curCPosY = pu.ly() + (pu.lheight() >> 1);

#if !IBC_LIST_MODIFY && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const int cuPelX    = pu.lx();
    const int cuPelY    = pu.ly();
    const int roiWidth  = pu.lwidth();
    const int roiHeight = pu.lheight();
    const int picWidth  = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
    const int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
    const int ctuWidth  = pu.cs->slice->getSPS()->getMaxCUWidth();
#endif

    if (miNeighbor.rribcFlipType == 1)
    {
      int shift = (cPos->x - curCPosX) << 1;
      if (shift)
      {
        int storeHor = miNeighbor.mv[0].getHor();
        miNeighbor.mv[0].setHor(storeHor + (shift << 4));
#if !IBC_LIST_MODIFY && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        int xPred = miNeighbor.mv[0].getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
        int yPred = miNeighbor.mv[0].getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
#endif
#if IBC_LIST_MODIFY || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        if (!checkIsIBCCandidateValid(pu, miNeighbor))
#else
        if (!isValidBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, ctuWidth))
#endif
        {
          miNeighbor.mv[0].setHor(storeHor);
        }
      }
    }
    else if (miNeighbor.rribcFlipType == 2)
    {
      int shift = (cPos->y - curCPosY) << 1;
      if (shift)
      {
        int storeVer = miNeighbor.mv[0].getVer();
        miNeighbor.mv[0].setVer(storeVer + (shift << 4));
#if !IBC_LIST_MODIFY && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        int xPred = miNeighbor.mv[0].getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
        int yPred = miNeighbor.mv[0].getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
#endif
#if IBC_LIST_MODIFY || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        if (!checkIsIBCCandidateValid(pu, miNeighbor))
#else
        if (!isValidBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, ctuWidth))
#endif
        {
          miNeighbor.mv[0].setVer(storeVer);
        }
      }
    }
  }
}
#endif

bool PU::isValidBv(const PredictionUnit& pu, int xPos, int yPos, int width, int height, int picWidth, int picHeight, int xBv, int yBv, int ctuSize
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                 , int xFilterTap, int yFilterTap, ComponentID compID
#endif
)
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int szShiftHor = ::getComponentScaleX(compID, pu.chromaFormat);
  const int szShiftVer = ::getComponentScaleY(compID, pu.chromaFormat);
  int refLeftX   = xPos + xBv;
  int refRightX  = refLeftX + width  - 1 - szShiftHor;
  int refTopY    = yPos + yBv;
  int refBottomY = refTopY + height - 1 - szShiftVer;

#if JVET_AH0200_INTRA_TMP_BV_REORDER
  if (pu.cs->sps->getIBCFracFlag() || pu.cs->sps->getUseIntraTMP())
#else
  if (pu.cs->sps->getIBCFracFlag())
#endif
  {
    CHECKD((xFilterTap & 1) != 0 || (yFilterTap & 1) != 0, "The number of interpolation filter taps for IBC has to be an even number");
    if (xFilterTap > 0)
    {
      refLeftX  -= ((xFilterTap >> 1) - 1 - szShiftHor);
      refRightX +=  (xFilterTap >> 1);
    }
    if (yFilterTap > 0)
    {
      refTopY    -= ((yFilterTap >> 1) - 1 - szShiftVer);
      refBottomY +=  (yFilterTap >> 1);
    }
  }
#else
  const int refRightX  = xPos + xBv + width - 1;
  const int refBottomY = yPos + yBv + height - 1;
#endif

  // check whether bottom-right sample is definitely not yet reconstructed
  if (refRightX >= xPos && refBottomY >= yPos)
  {
    return false;
  }

#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int refLeftX = xPos + xBv;
  const int refTopY  = yPos + yBv;
#endif
#if JVET_Z0153_IBC_EXT_REF
  // check whether out-of-picture sample is accessed (note: bottom will be checked later CTU-wisely)
  if (refLeftX < 0 || refTopY < 0 || refRightX >= picWidth)
  {
    return false;
  }

#endif

  const int ctuSizeLog2 = floorLog2(ctuSize);

  const int curCtuCol = xPos >> ctuSizeLog2;
  const int curCtuRow = yPos >> ctuSizeLog2;

  const int refTopCtuRow    = refTopY >> ctuSizeLog2;
  const int refBottomCtuRow = refBottomY >> ctuSizeLog2;
#if !JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA
  const int refLeftCtuCol   = refLeftX >> ctuSizeLog2;
#endif
  const int refRightCtuCol  = refRightX >> ctuSizeLog2;


#if JVET_Z0153_IBC_EXT_REF
  // Don't search the below CTU row
  if (refBottomCtuRow > curCtuRow)
#else
  // check whether top or bottom is in different CTU row
  if (curCtuRow != refTopCtuRow || curCtuRow != refBottomCtuRow)
#endif
  {
    return false;
  }

#if JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA
  if (refTopCtuRow == curCtuRow && refRightCtuCol > curCtuCol)
  {
    return false;
  }
#else
#if JVET_Z0153_IBC_EXT_REF
  int numAboveCtuRows = ctuSize < 256 ? 2 : 1;
  if (refTopCtuRow + numAboveCtuRows < curCtuRow)
  {
    return false;
  }
  if (refTopCtuRow == curCtuRow && refRightCtuCol > curCtuCol)
  {
    return false;
  }
  if (refTopCtuRow + numAboveCtuRows == curCtuRow && refLeftCtuCol + numAboveCtuRows < curCtuCol)
  {
    return false;
  }
#else
  // number of CTUs to the left that may be referenced. When CTU size is 128x128, this includes a CTU to the
  // left that may be partially referenced
#if CTU_256
  constexpr int IBC_REF_WINDOW_SIZE = 1 << (2 * MAX_CU_DEPTH);
  const int     numLeftCTUs = std::min((IBC_REF_WINDOW_SIZE >> 2 * ctuSizeLog2) - (ctuSizeLog2 < MAX_CU_DEPTH ? 1 : 0), curCtuCol);
#else
  constexpr int IBC_REF_WINDOW_SIZE = 1 << (2 * 7);
  const int     numLeftCTUs = std::min((IBC_REF_WINDOW_SIZE >> 2 * ctuSizeLog2) - (ctuSizeLog2 < 7 ? 1 : 0), curCtuCol);
#endif
  if (refRightCtuCol > curCtuCol || refLeftCtuCol < curCtuCol - numLeftCTUs)
  {
    return false;
  }

#endif

  // check whether in same tile
  if (pu.cs->pps->getNumTiles() > 1 && refLeftCtuCol != curCtuCol)
  {
    const TileIdx curTileIdx = pu.cs->pps->getTileIdx(curCtuCol, curCtuRow);
#if JVET_Z0153_IBC_EXT_REF
          TileIdx  refTileIdx = pu.cs->pps->getTileIdx(refLeftCtuCol, refTopCtuRow);
#else
    const TileIdx refTileIdx = pu.cs->pps->getTileIdx(refLeftCtuCol, curCtuRow);
#endif
    if (curTileIdx != refTileIdx)
    {
      return false;
    }
#if JVET_Z0153_IBC_EXT_REF
    refTileIdx = pu.cs->pps->getTileIdx(refRightCtuCol, refBottomCtuRow);
    if (curTileIdx != refTileIdx)
    {
      return false;
    }
#endif
  }

#if !JVET_Z0153_IBC_EXT_REF
  // if part of ref block is in the left CTU, some area can be referred from the not-yet updated local CTU buffer
#if CTU_256
  if (ctuSizeLog2 == MAX_CU_DEPTH && refLeftCtuCol == curCtuCol - 1)
#else
  if (ctuSizeLog2 == 7 && refLeftCtuCol == curCtuCol - 1)
#endif
  {
    // ref block's collocated block in current CTU
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const Position refPosCol(refLeftX + ctuSize, refTopY);
#else
    const Position refPosCol      = pu.Y().topLeft().offset(xBv + ctuSize, yBv);
#endif
#if CTU_256
    uint32_t gridMask = ~( (1<<(ctuSizeLog2 - 1)) - 1 );
    int offsetGridx = refPosCol.x & gridMask;
    int offsetGridy = refPosCol.y & gridMask;
    const Position refPosColGrid = {offsetGridx, offsetGridy};
#else
    const Position refPosColGrid = { refPosCol.x & ~63, refPosCol.y & ~63 };
#endif
    if (pu.cs->isDecomp(refPosColGrid, ChannelType::LUMA))
    {
      return false;
    }
    if (refPosColGrid == pu.Y().topLeft())
    {
      return false;
    }
  }
#endif

#endif // #if JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA

  // in the same CTU, or valid area from left CTU. Check if the reference block is already coded
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (compID != COMPONENT_Y)
  {
    refRightX  >>= szShiftHor;
    refBottomY >>= szShiftVer;
  }
  const Position refPosBR(refRightX, refBottomY);
  return pu.cs->isDecomp(refPosBR, toChannelType(compID));
#else
  const Position refPosBR = pu.Y().bottomRight().offset(xBv, yBv);
  return pu.cs->isDecomp(refPosBR, ChannelType::LUMA);
#endif
}

void PU::getIBCMergeCandidates(const PredictionUnit& pu, MergeCtx& mrgCtx, const int mrgCandIdx)
{
  // fill list of candidates up to candidate number mrgCandIdx

  const CodingStructure &cs = *pu.cs;
#if IBC_ARMC_TM
  const uint32_t maxNumMergeCand = IBC_MRG_MAX_NUM_CANDS_MEM;
#else
  const uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumIBCMergeCand();
#endif
  uint32_t       mvdSimilarityThresh = 1;

#if GDR_ENABLED
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder && cs.picture->gdrParam.inGdrInterval
                                && cs.isClean(pu.Y().topRight(), ChannelType::LUMA);
  bool  allCandSolidInAbove = true;
#endif

  for (uint32_t ui = 0; ui < maxNumMergeCand; ++ui)
  {
#if defined(TOOLS)
    mrgCtx.initMrgCand(ui);
#else // #if X_REFACTOR_1
    mrgCtx.bcwIdx[ui]                           = BCW_DEFAULT;
    mrgCtx.interDirNeighbours[ui]               = 0;
    mrgCtx.mvFieldNeighbours[ui][0].refIdx      = NOT_VALID;
    mrgCtx.mvFieldNeighbours[ui][1].refIdx      = NOT_VALID;
#endif
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[ui][0] = true;
      mrgCtx.mvSolid[ui][1] = true;
      mrgCtx.mvValid[ui][0] = true;
      mrgCtx.mvValid[ui][1] = true;
    }
#endif
#if !defined(TOOLS)
    mrgCtx.useAltHpelIf[ui] = false;
#endif
  }

#if JVET_AC0112_IBC_LIC || JVET_AA0070_RRIBC
  auto resetFlags = [](const PredictionUnit& pu, MergeCtx& ctx, int candIdx)
  {
#if JVET_AC0112_IBC_LIC
    ctx.ibcLicFlags[candIdx] = false;
#endif
#if JVET_AA0070_RRIBC
    ctx.rribcFlipTypes[candIdx] = 0;
#endif
  };
#endif

#if IBC_ARMC_TM
  mrgCtx.numValidMergeCand = pu.cs->sps->getMaxNumIBCMergeCand();
#else
  mrgCtx.numValidMergeCand = maxNumMergeCand;
#endif
  // compute the location of the current PU

  int cnt = 0;

#if IBC_LIST_MODIFY
  const Position posLT = pu.Y().topLeft();
#endif
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();

#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_AA0070_RRIBC
  MotionInfo miDummy;   // to be used as reference for unavailable MotionInfo
#endif

  const bool isGt4x4 = pu.lumaSize().area() > 16;

  //left
  const PredictionUnit* puLeft        = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);
#if INTRA_TMP
  const bool isAvailableA1 = puLeft && pu.cu != puLeft->cu && (CU::isIBC(*puLeft->cu) || puLeft->cu->tmpFlag);
#else
  const bool isAvailableA1 = puLeft && pu.cu != puLeft->cu && CU::isIBC(*puLeft->cu);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
  MotionInfo miLeft;
#else
  const MotionInfo&     miLeft        = isGt4x4 && isAvailableA1 ? puLeft->getMotionInfo(posLB.offset(-1, 0)) : miDummy;
#endif
  if (isGt4x4 && isAvailableA1)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    miLeft = puLeft->getMotionInfo(posLB.offset(-1, 0));
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miLeft.useAltHpelIf = pu.mergeFlag ? miLeft.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
    Position cPos(puLeft->lx() + (puLeft->lwidth() >> 1), puLeft->ly() + (puLeft->lheight() >> 1));
    rribcAdjustMotion(pu, &cPos, miLeft);
#endif
#if IBC_LIST_MODIFY
    if (checkIsIBCCandidateValid(pu, miLeft))
    {
#endif
    // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
    mrgCtx.interDirNeighbours[cnt] = 1;
#else
    mrgCtx.interDirNeighbours[cnt] = miLeft.interDir;
#endif
    // get Mv from Left
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mrgCtx.useAltHpelIf[cnt] = miLeft.useAltHpelIf;
#endif
#if JVET_AA0070_RRIBC
    mrgCtx.rribcFlipTypes[cnt] = miLeft.isIBCmot
#if JVET_AA0061_IBC_MBVD
                              && !pu.ibcMbvdMergeFlag
#endif
                               ? miLeft.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
    mrgCtx.ibcLicFlags[cnt] = miLeft.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miLeft.useIbcLic : false;
#else
    mrgCtx.ibcLicFlags[cnt] = miLeft.isIBCmot ? miLeft.useIbcLic : false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
    mrgCtx.ibcLicFlags[cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miLeft.useIbcLic;
#else
    mrgCtx.ibcLicFlags[cnt] = miLeft.useIbcLic;
#endif
#endif
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[cnt][0] = cs.isClean(posLB.offset(-1, 0), pu.chType);
    }
#endif
    if (mrgCandIdx == cnt)
    {
      return;
    }
    cnt++;

    // early termination
    if (cnt == maxNumMergeCand)
    {
      return;
    }
#if IBC_LIST_MODIFY
    }
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
    if (miLeft.isIBCmot && miLeft.interDir == 3)
    {
      MotionInfo miLeftL1 = miLeft;
      miLeftL1.mv[0] = miLeft.mv[1];
      miLeftL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
      rribcAdjustMotion(pu, &cPos, miLeftL1);
#endif

#if IBC_LIST_MODIFY
      if (checkIsIBCCandidateValid(pu, miLeftL1))
      {
#endif
      // get Inter Dir
      mrgCtx.interDirNeighbours[cnt] = 1;
      // get Mv from Left
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeftL1.mv[0], miLeftL1.refIdx[0]);
#if JVET_AA0070_RRIBC
      mrgCtx.rribcFlipTypes[cnt] = miLeftL1.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                && !pu.ibcMbvdMergeFlag
#endif
                                 ? miLeftL1.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
      mrgCtx.ibcLicFlags[cnt] = miLeftL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miLeftL1.useIbcLic : false;
#else
      mrgCtx.ibcLicFlags[cnt] = miLeftL1.isIBCmot? miLeftL1.useIbcLic : false;
#endif
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        mrgCtx.mvSolid[cnt][0] = cs.isClean(posLB.offset(-1, 0), pu.chType);
      }
#endif
      if (mrgCandIdx == cnt)
      {
        return;
      }
      cnt++;

      // early termination
      if (cnt == maxNumMergeCand)
      {
        return;
      }
#if IBC_LIST_MODIFY
      }
#endif
    }
#endif
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    return;
  }

  // above
  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);
#if INTRA_TMP
  bool isAvailableB1 = puAbove && pu.cu != puAbove->cu && (CU::isIBC(*puAbove->cu) || puAbove->cu->tmpFlag);
#else
  bool isAvailableB1 = puAbove && pu.cu != puAbove->cu && CU::isIBC(*puAbove->cu);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
  MotionInfo miAbove;
#else
  const MotionInfo&     miAbove = isGt4x4 && isAvailableB1 ? puAbove->getMotionInfo(posRT.offset(0, -1)) : miDummy;
#endif
  if (isGt4x4 && isAvailableB1)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    miAbove = puAbove->getMotionInfo(posRT.offset(0, -1));
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miAbove.useAltHpelIf = pu.mergeFlag ? miAbove.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
    Position cPos(puAbove->lx() + (puAbove->lwidth() >> 1), puAbove->ly() + (puAbove->lheight() >> 1));
    rribcAdjustMotion(pu, &cPos, miAbove);
#endif

    if (!isAvailableA1 || miAbove != miLeft)
    {
#if IBC_LIST_MODIFY
      if (checkIsIBCCandidateValid(pu, miAbove))
      {
#endif
      // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
      mrgCtx.interDirNeighbours[cnt] = 1;
#else
      mrgCtx.interDirNeighbours[cnt] = miAbove.interDir;
#endif
      // get Mv from Above
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAbove.mv[0], miAbove.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      mrgCtx.useAltHpelIf[cnt] = miAbove.useAltHpelIf;
#endif
#if JVET_AA0070_RRIBC
      mrgCtx.rribcFlipTypes[cnt] = miAbove.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                && !pu.ibcMbvdMergeFlag
#endif
                                ? miAbove.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
      mrgCtx.ibcLicFlags[cnt] = miAbove.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAbove.useIbcLic : false;
#else
      mrgCtx.ibcLicFlags[cnt] = miAbove.isIBCmot ? miAbove.useIbcLic : false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
    mrgCtx.ibcLicFlags[cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miAbove.useIbcLic;
#else
    mrgCtx.ibcLicFlags[cnt] = miAbove.useIbcLic;
#endif
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        mrgCtx.mvSolid[cnt][0] = cs.isClean(posRT.offset(0, -1), pu.chType);
      }
#endif
      if (mrgCandIdx == cnt)
      {
        return;
      }

      cnt++;

      // early termination
      if (cnt == maxNumMergeCand)
      {
        return;
      }
#if IBC_LIST_MODIFY
      }
#endif
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (miAbove.isIBCmot && miAbove.interDir == 3 && (!isAvailableA1 || (miAbove != miLeft)))
    {
      MotionInfo miAboveL1 = miAbove;
      miAboveL1.mv[0] = miAbove.mv[1];
      miAboveL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
      rribcAdjustMotion(pu, &cPos, miAboveL1);
#endif

#if IBC_LIST_MODIFY
      if (checkIsIBCCandidateValid(pu, miAboveL1))
      {
#endif
      // get Inter Dir
      mrgCtx.interDirNeighbours[cnt] = 1;
      // get Mv from Above
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveL1.mv[0], miAboveL1.refIdx[0]);
#if JVET_AA0070_RRIBC
      mrgCtx.rribcFlipTypes[cnt] = miAboveL1.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                && !pu.ibcMbvdMergeFlag
#endif
                                 ? miAboveL1.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
      mrgCtx.ibcLicFlags[cnt] = miAboveL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAboveL1.useIbcLic : false;
#else
      mrgCtx.ibcLicFlags[cnt] = miAboveL1.isIBCmot ? miAboveL1.useIbcLic : false;
#endif
#endif

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        mrgCtx.mvSolid[cnt][0] = cs.isClean(posRT.offset(0, -1), pu.chType);
      }
#endif
      if (mrgCandIdx == cnt)
      {
        return;
      }
      cnt++;

      // early termination
      if (cnt == maxNumMergeCand)
      {
        return;
      }
#if IBC_LIST_MODIFY
      }
#endif
    }
#endif
  }

#if IBC_LIST_MODIFY
  // above right
  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);
#if INTRA_TMP
  bool isAvailableB0 = puAboveRight && pu.cu != puAboveRight->cu && (CU::isIBC(*puAboveRight->cu) || puAboveRight->cu->tmpFlag);
#else
  bool isAvailableB0 = puAboveRight && pu.cu != puAboveRight->cu && CU::isIBC(*puAboveRight->cu);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
  MotionInfo miAboveRight;
#else
  const MotionInfo& miAboveRight = (isGt4x4 && isAvailableB0) ? puAboveRight->getMotionInfo(posRT.offset(1, -1)) : miDummy;
#endif
  if (isGt4x4 && isAvailableB0)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    miAboveRight = puAboveRight->getMotionInfo(posRT.offset(1, -1));
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miAboveRight.useAltHpelIf = pu.mergeFlag ? miAboveRight.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
    Position cPos(puAboveRight->lx() + (puAboveRight->lwidth() >> 1), puAboveRight->ly() + (puAboveRight->lheight() >> 1));
    rribcAdjustMotion(pu, &cPos, miAboveRight);
#endif

    if ((!isAvailableB1 || (miAbove != miAboveRight)) && (!isAvailableA1 || (miLeft != miAboveRight)))
    {
      if (checkIsIBCCandidateValid(pu, miAboveRight))
      {
        // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
        mrgCtx.interDirNeighbours[cnt] = 1;
#else
        mrgCtx.interDirNeighbours[cnt] = miAboveRight.interDir;
#endif
        // get Mv from Above-right
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        mrgCtx.useAltHpelIf[cnt] = miAboveRight.useAltHpelIf;
#endif
#if JVET_AA0070_RRIBC
        mrgCtx.rribcFlipTypes[cnt] = miAboveRight.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                  && !pu.ibcMbvdMergeFlag
#endif
                                   ? miAboveRight.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
        mrgCtx.ibcLicFlags[cnt] = miAboveRight.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAboveRight.useIbcLic : false;
#else
        mrgCtx.ibcLicFlags[cnt] = miAboveRight.isIBCmot? miAboveRight.useIbcLic : false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
    mrgCtx.ibcLicFlags[cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miAboveRight.useIbcLic;
#else
    mrgCtx.ibcLicFlags[cnt] = miAboveRight.useIbcLic;
#endif
#endif
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          mrgCtx.mvSolid[cnt][0] = cs.isClean(posRT.offset(1, -1), pu.chType);
        }
#endif

        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;

        // early termination
        if (cnt == maxNumMergeCand)
        {
          return;
        }
      }
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (miAboveRight.isIBCmot && miAboveRight.interDir == 3 && (!isAvailableB1 || (miAbove != miAboveRight)) && (!isAvailableA1 || (miLeft != miAboveRight)))
    {
      MotionInfo miAboveRightL1 = miAboveRight;
      miAboveRightL1.mv[0] = miAboveRightL1.mv[1];
      miAboveRightL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
      rribcAdjustMotion(pu, &cPos, miAboveRightL1);
#endif

      if (checkIsIBCCandidateValid(pu, miAboveRightL1))
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = 1;
        // get Mv from Above-right
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRightL1.mv[0], miAboveRightL1.refIdx[0]);
#if JVET_AA0070_RRIBC
        mrgCtx.rribcFlipTypes[cnt] = miAboveRightL1.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                  && !pu.ibcMbvdMergeFlag
#endif
                                   ? miAboveRightL1.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
        mrgCtx.ibcLicFlags[cnt] = miAboveRightL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAboveRightL1.useIbcLic : false;
#else
        mrgCtx.ibcLicFlags[cnt] = miAboveRightL1.isIBCmot? miAboveRightL1.useIbcLic : false;
#endif
#endif

        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;

        // early termination
        if (cnt == maxNumMergeCand)
        {
          return;
        }
      }
    }
#endif
  }

  //left bottom
  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);
#if INTRA_TMP
  bool isAvailableA0 = puLeftBottom && pu.cu != puLeftBottom->cu && (CU::isIBC(*puLeftBottom->cu) || puLeftBottom->cu->tmpFlag);
#else
  bool isAvailableA0 = puLeftBottom && pu.cu != puLeftBottom->cu && CU::isIBC(*puLeftBottom->cu);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
  MotionInfo miBelowLeft;
#else
  const MotionInfo& miBelowLeft = (isGt4x4 && isAvailableA0) ? puLeftBottom->getMotionInfo(posLB.offset(-1, 1)) : miDummy;
#endif
  if (isGt4x4 && isAvailableA0)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    miBelowLeft = puLeftBottom->getMotionInfo(posLB.offset(-1, 1));
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miBelowLeft.useAltHpelIf = pu.mergeFlag ? miBelowLeft.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
    Position cPos(puLeftBottom->lx() + (puLeftBottom->lwidth() >> 1), puLeftBottom->ly() + (puLeftBottom->lheight() >> 1));
    rribcAdjustMotion(pu, &cPos, miBelowLeft);
#endif

    if ((!isAvailableA1 || (miBelowLeft != miLeft)) && (!isAvailableB1 || (miBelowLeft != miAbove)) && (!isAvailableB0 || (miBelowLeft != miAboveRight)))
    {
      if (checkIsIBCCandidateValid(pu, miBelowLeft))
      {
        // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
        mrgCtx.interDirNeighbours[cnt] = 1;
#else
        mrgCtx.interDirNeighbours[cnt] = miBelowLeft.interDir;
#endif
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        mrgCtx.useAltHpelIf[cnt] = miBelowLeft.useAltHpelIf;
#endif
#if JVET_AA0070_RRIBC
        mrgCtx.rribcFlipTypes[cnt] = miBelowLeft.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                  && !pu.ibcMbvdMergeFlag
#endif
                                   ? miBelowLeft.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
        mrgCtx.ibcLicFlags[cnt] = miBelowLeft.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miBelowLeft.useIbcLic : false;
#else
        mrgCtx.ibcLicFlags[cnt] = miBelowLeft.isIBCmot ? miBelowLeft.useIbcLic : false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
    mrgCtx.ibcLicFlags[cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miBelowLeft.useIbcLic;
#else
    mrgCtx.ibcLicFlags[cnt] = miBelowLeft.useIbcLic;
#endif
#endif
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          mrgCtx.mvSolid[cnt][0] = cs.isClean(posLB.offset(-1, 1), pu.chType);
        }
#endif

        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;

        // early termination
        if (cnt == maxNumMergeCand)
        {
          return;
        }
      }
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (miBelowLeft.isIBCmot && miBelowLeft.interDir == 3 && (!isAvailableA1 || (miBelowLeft != miLeft)) && (!isAvailableB1 || (miBelowLeft != miAbove)) && (!isAvailableB0 || (miBelowLeft != miAboveRight)))
    {
      MotionInfo miBelowLeftL1 = miBelowLeft;
      miBelowLeftL1.mv[0] = miBelowLeftL1.mv[1];
      miBelowLeftL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
      rribcAdjustMotion(pu, &cPos, miBelowLeftL1);
#endif

      if (checkIsIBCCandidateValid(pu, miBelowLeftL1))
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = 1;
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeftL1.mv[0], miBelowLeftL1.refIdx[0]);
#if JVET_AA0070_RRIBC
        mrgCtx.rribcFlipTypes[cnt] = miBelowLeftL1.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                  && !pu.ibcMbvdMergeFlag
#endif
                                   ? miBelowLeftL1.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
        mrgCtx.ibcLicFlags[cnt] = miBelowLeftL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miBelowLeftL1.useIbcLic : false;
#else
        mrgCtx.ibcLicFlags[cnt] = miBelowLeftL1.isIBCmot ? miBelowLeftL1.useIbcLic : false;
#endif
#endif

        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;

        // early termination
        if (cnt == maxNumMergeCand)
        {
          return;
        }
      }
    }
#endif
  }

  // above left
#if !IBC_ARMC_TM
  if (cnt < 4)
#endif
  {
    const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);
#if INTRA_TMP
    bool isAvailableB2 = puAboveLeft && pu.cu != puAboveLeft->cu && (CU::isIBC(*puAboveLeft->cu) || puAboveLeft->cu->tmpFlag);
#else
    bool isAvailableB2 = puAboveLeft && pu.cu != puAboveLeft->cu && CU::isIBC(*puAboveLeft->cu);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    MotionInfo miAboveLeft;
#else
    const MotionInfo& miAboveLeft = (isGt4x4 && isAvailableB2) ? puAboveLeft->getMotionInfo(posLT.offset(-1, -1)) : miDummy;
#endif
    if (isGt4x4 && isAvailableB2)
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
      miAboveLeft = puAboveLeft->getMotionInfo(posLT.offset(-1, -1));
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      miAboveLeft.useAltHpelIf = pu.mergeFlag ? miAboveLeft.useAltHpelIf : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
      Position cPos(puAboveLeft->lx() + (puAboveLeft->lwidth() >> 1), puAboveLeft->ly() + (puAboveLeft->lheight() >> 1));
      rribcAdjustMotion(pu, &cPos, miAboveLeft);
#endif

      if ((!isAvailableA1 || (miLeft != miAboveLeft)) && (!isAvailableB1 || (miAbove != miAboveLeft)) && (!isAvailableA0 || (miBelowLeft != miAboveLeft)) && (!isAvailableB0 || (miAboveRight != miAboveLeft)))
      {
        if (checkIsIBCCandidateValid(pu, miAboveLeft))
        {
          // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
          mrgCtx.interDirNeighbours[cnt] = 1;
#else
          mrgCtx.interDirNeighbours[cnt] = miAboveLeft.interDir;
#endif
          mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          mrgCtx.useAltHpelIf[cnt] = miAboveLeft.useAltHpelIf;
#endif
#if JVET_AA0070_RRIBC
          mrgCtx.rribcFlipTypes[cnt] = miAboveLeft.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                    && !pu.ibcMbvdMergeFlag
#endif
                                     ? miAboveLeft.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
          mrgCtx.ibcLicFlags[cnt] = miAboveLeft.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAboveLeft.useIbcLic : false;
#else
          mrgCtx.ibcLicFlags[cnt] = miAboveLeft.isIBCmot ? miAboveLeft.useIbcLic : false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
          mrgCtx.ibcLicFlags[cnt] = mrgCtx.rribcFlipTypes[cnt] ? false : miAboveLeft.useIbcLic;
#else
          mrgCtx.ibcLicFlags[cnt] = miAboveLeft.useIbcLic;
#endif
#endif
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            mrgCtx.mvSolid[cnt][0] = cs.isClean(posLT.offset(-1, -1), pu.chType);
          }
#endif

          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;

          // early termination
          if (cnt == maxNumMergeCand)
          {
            return;
          }
        }
      }
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (miAboveLeft.isIBCmot && miAboveLeft.interDir == 3 &&
        (!isAvailableA1 || (miLeft != miAboveLeft)) && (!isAvailableB1 || (miAbove != miAboveLeft)) && (!isAvailableA0 || (miBelowLeft != miAboveLeft)) && (!isAvailableB0 || (miAboveRight != miAboveLeft)))
      {
        MotionInfo miAboveLeftL1 = miAboveLeft;
        miAboveLeftL1.mv[0] = miAboveLeftL1.mv[1];
        miAboveLeftL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
        rribcAdjustMotion(pu, &cPos, miAboveLeftL1);
#endif

        if (checkIsIBCCandidateValid(pu, miAboveLeftL1))
        {
          // get Inter Dir
          mrgCtx.interDirNeighbours[cnt] = 1;
          mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeftL1.mv[0], miAboveLeftL1.refIdx[0]);
#if JVET_AA0070_RRIBC
          mrgCtx.rribcFlipTypes[cnt] = miAboveLeftL1.isIBCmot
#if JVET_AA0061_IBC_MBVD
                                    && !pu.ibcMbvdMergeFlag
#endif
                                     ? miAboveLeftL1.rribcFlipType : 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
          mrgCtx.ibcLicFlags[cnt] = miAboveLeftL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miAboveLeftL1.useIbcLic : false;
#else
          mrgCtx.ibcLicFlags[cnt] = miAboveLeftL1.isIBCmot ? miAboveLeftL1.useIbcLic : false;
#endif
#endif

          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;

          // early termination
          if (cnt == maxNumMergeCand)
          {
            return;
          }
        }
      }
#endif
    }
  }
#endif


  if (cnt != maxNumMergeCand)
  {
#if GDR_ENABLED
    bool allCandSolidInAbove = true;
#endif
#if IBC_ARMC_TM
    bool found = addIbcMergeHmvpCand(cs, mrgCtx, mrgCandIdx, maxNumMergeCand, cnt, pu
#if GDR_ENABLED
                                   , allCandSolidInAbove
#endif
                                   , mvdSimilarityThresh);

#else

    const bool found = addMergeHmvpCand(cs, mrgCtx, mrgCandIdx, maxNumMergeCand, cnt, isAvailableA1, miLeft,
                                        isAvailableB1, miAbove
#if !IBC_ARMC_TM
                                      , true, isGt4x4
#endif
#if GDR_ENABLED || IBC_LIST_MODIFY
                                      , pu
#if GDR_ENABLED
                                      , allCandSolidInAbove
#endif
#endif
                                      , mvdSimilarityThresh
                                      );
#endif

    if (found)
    {
      return;
    }

#if IBC_ARMC_TM
    if (cnt == maxNumMergeCand)
    {
      return;
    }
#endif
  }

#if JVET_AG0091_ARBVP
  if (cnt > 0 && cnt < maxNumMergeCand)
  {
    MotionInfo miCascaded;
    int        offsetX = 0;
    int        offsetY = 0;
    Mv         cMv;
    Position posCand[5] = { pu.Y().center(), pu.Y().topLeft(), pu.Y().topRight(), pu.Y().bottomLeft(), pu.Y().bottomRight() };
#if JVET_AA0070_RRIBC
    int cPosCurX = pu.lx() + (pu.lwidth() >> 1);
    int cPosCurY = pu.ly() + (pu.lheight() >> 1);
    int thW = (pu.lwidth() >> 1) * 3;
    int thH = (pu.lheight() >> 1) * 3;
#endif
    int checkNum = cnt;
    for (int mergeIndex = 0; mergeIndex < checkNum; mergeIndex++)
    {
      cMv = mrgCtx.mvFieldNeighbours[mergeIndex][0].mv;
      cMv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
      offsetX = cMv.getHor();
      offsetY = cMv.getVer();
      for (int n = 0; n < 5; n++)
      {
        const PredictionUnit* puCascaded = cs.getPURestricted(posCand[n].offset(offsetX, offsetY), pu, pu.chType);
        bool                  isAvailableCascaded = puCascaded && pu.cu != puCascaded->cu
                                                 && (CU::isIBC(*puCascaded->cu)
#if INTRA_TMP
                                                 || puCascaded->cu->tmpFlag
#endif
                                                 );
        if (isGt4x4 && isAvailableCascaded)
        {
          miCascaded = puCascaded->getMotionInfo(posCand[n].offset(offsetX, offsetY));
#if JVET_AA0070_RRIBC
          Position cPos(puCascaded->lx() + (puCascaded->lwidth() >> 1),
            puCascaded->ly() + (puCascaded->lheight() >> 1));
          if (pu.mergeFlag || ((abs(cPosCurX - (int)cPos.x) <= thW) && (abs(cPosCurY - (int)cPos.y) <= thH)))
          {
            rribcAdjustMotion(pu, &cPos, miCascaded);
          }
#endif
          MotionInfo miCascadedL0 = miCascaded;
          miCascadedL0.mv[0] += mrgCtx.mvFieldNeighbours[mergeIndex][0].mv;
          if ((miCascaded.refIdx[0] != -1) && checkIsIBCCandidateValid(pu, miCascadedL0))
          {
            // get Inter Dir
#if JVET_AE0169_BIPREDICTIVE_IBC
            mrgCtx.interDirNeighbours[cnt] = 1;
#else
            mrgCtx.interDirNeighbours[cnt] = miCascaded.interDir;
#endif
            mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miCascadedL0.mv[0], miCascaded.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            mrgCtx.useAltHpelIf[cnt] = pu.mergeFlag ? false : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
            mrgCtx.rribcFlipTypes[cnt] = 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
            mrgCtx.ibcLicFlags[cnt] =
              miCascaded.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miCascaded.useIbcLic : false;
#else
            mrgCtx.ibcLicFlags[cnt] = miCascaded.isIBCmot ? miCascaded.useIbcLic : false;
#endif
            mrgCtx.ibcLicFlags[cnt] |= mrgCtx.ibcLicFlags[mergeIndex];
#endif

#if GDR_ENABLED
            if (isEncodeGdrClean)
            {
              bool mvISolid = mrgCtx.mvSolid[mergeIndex][0];
              bool mvJSolid = cs.isClean(posCand[n].offset(offsetX, offsetY), pu.chType);
              bool mvSolid = true;
              mvSolid = mvISolid && mvJSolid && allCandSolidInAbove;
              mrgCtx.mvSolid[cnt][0] = mvSolid;
              allCandSolidInAbove &= mvSolid;
            }
#endif

            if (!mrgCtx.xCheckSimilarIbcMotion(cnt, mvdSimilarityThresh))
            {
              if (mrgCandIdx == cnt)
              {
                return;
              }
              cnt++;
              // early termination
              if (cnt == maxNumMergeCand)
              {
                return;
              }
            }
          }

#if JVET_AE0169_BIPREDICTIVE_IBC
          if (miCascaded.isIBCmot && miCascaded.interDir == 3)
          {
            MotionInfo miCascadedL1 = miCascaded;
            miCascadedL1.mv[0] = miCascadedL1.mv[1];
            miCascadedL1.refIdx[1] = -1;
#if JVET_AA0070_RRIBC
            if (pu.mergeFlag || ((abs(cPosCurX - (int)cPos.x) <= thW) && (abs(cPosCurY - (int)cPos.y) <= thH)))
            {
              rribcAdjustMotion(pu, &cPos, miCascadedL1);
            }
#endif
            miCascadedL1.mv[0] += mrgCtx.mvFieldNeighbours[mergeIndex][0].mv;

            if (checkIsIBCCandidateValid(pu, miCascadedL1))
            {
              // get Inter Dir
              mrgCtx.interDirNeighbours[cnt] = 1;
              mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miCascadedL1.mv[0], miCascadedL1.refIdx[0]);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              mrgCtx.useAltHpelIf[cnt] = pu.mergeFlag ? false : (pu.cu->imv == IMV_HPEL);
#endif
#if JVET_AA0070_RRIBC
              mrgCtx.rribcFlipTypes[cnt] = 0;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AA0070_RRIBC
              mrgCtx.ibcLicFlags[cnt] =
                miCascadedL1.isIBCmot && mrgCtx.rribcFlipTypes[cnt] == 0 ? miCascadedL1.useIbcLic : false;
#else
              mrgCtx.ibcLicFlags[cnt] = miCascadedL1.isIBCmot ? miCascadedL1.useIbcLic : false;
#endif
              mrgCtx.ibcLicFlags[cnt] |= mrgCtx.ibcLicFlags[mergeIndex];
#endif

              {
                if (mrgCandIdx == cnt)
                {
                  return;
                }
                cnt++;

                // early termination
                if (cnt == maxNumMergeCand)
                {
                  return;
                }
              }
            }
          }
#endif
        } // if (isGt4x4 && isAvailableCascaded)
      }
    } // mergeIndex
  }
#endif

#if IBC_LIST_MODIFY
  // pairwise-average candidates
  if (cnt > 1 && cnt < maxNumMergeCand)
  {
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(0, 0), NOT_VALID);
    mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(0, 0), NOT_VALID);

    // both MVs are valid, average these two MVs
    const Mv& mvI = mrgCtx.mvFieldNeighbours[0][0].mv;
    const Mv& mvJ = mrgCtx.mvFieldNeighbours[1][0].mv;

    // average two MVs
    Mv avgMv = mvI;
    avgMv += mvJ;
    avgMv >>= 1;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if(!pu.cs->sps->getIBCFracFlag())
    {
#endif
    avgMv.roundToPrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    }
#endif
    MotionInfo miAvg;
    miAvg.mv[0] = avgMv;
    miAvg.refIdx[0] = IBC_REF_IDX;
    if (checkIsIBCCandidateValid(pu, miAvg))
    {
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(avgMv, IBC_REF_IDX);
#if JVET_AC0112_IBC_LIC || JVET_AA0070_RRIBC
      resetFlags(pu, mrgCtx, cnt);
#endif
#if GDR_ENABLED
      // GDR: Pairwise single I,J candidate
      if (isEncodeGdrClean)
      {
        bool mvISolid = mrgCtx.mvSolid[0][0];
        bool mvJSolid = mrgCtx.mvSolid[1][0];
        bool mvSolid = true;
        mvSolid = mvISolid && mvJSolid && allCandSolidInAbove;
        mrgCtx.mvSolid[cnt][0] = mvSolid;
        allCandSolidInAbove &= mvSolid;
      }
#endif
      mrgCtx.interDirNeighbours[cnt] = 1;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      mrgCtx.useAltHpelIf[cnt] = pu.mergeFlag ? false : (pu.cu->imv == IMV_HPEL);
#endif
      if (!mrgCtx.xCheckSimilarIbcMotion(cnt, mvdSimilarityThresh))
      {
        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;

        // early termination
        if (cnt == maxNumMergeCand)
        {
          return;
        }
      }
    }
  }
#endif

  while (cnt < maxNumMergeCand)
  {
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(0, 0), IBC_REF_IDX);
    mrgCtx.interDirNeighbours[cnt] = 1;
#if JVET_AC0112_IBC_LIC || JVET_AA0070_RRIBC
    resetFlags(pu, mrgCtx, cnt);
#endif
#if GDR_ENABLED
    // GDR: zero mv(0,0)
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[cnt][0] = allCandSolidInAbove;
    }
#endif
    if (mrgCandIdx == cnt)
    {
      return;
    }
    cnt++;
  }

#if !IBC_ARMC_TM
  mrgCtx.numValidMergeCand = cnt;
#endif

}

#if IBC_LIST_MODIFY || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
bool PU::checkIsIBCCandidateValid(const PredictionUnit& pu
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                ,       MotionInfo miNeighbor
#else
                                , const MotionInfo miNeighbor
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                ,       int filterIdx
#endif
                                ,       bool isRefTemplate
                                ,       bool isRefAbove
)
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  int roiWidth  = (isRefTemplate && !isRefAbove) ? ARMC_MERGE_TEMPLATE_SIZE : pu.lwidth();
  int roiHeight = (isRefTemplate &&  isRefAbove) ? ARMC_MERGE_TEMPLATE_SIZE : pu.lheight();
  uint32_t validType = checkValidBv(pu, COMPONENT_Y, roiWidth, roiHeight, miNeighbor.mv[REF_PIC_LIST_0], true, filterIdx);
  return validType != IBC_BV_INVALID;
#else
  Mv bv = miNeighbor.mv[REF_PIC_LIST_0];
  bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE); // used for only integer resolution
  const int cuPelX = pu.Y().x;
  const int cuPelY = pu.Y().y;
  int roiWidth  = (isRefTemplate && !isRefAbove) ? ARMC_MERGE_TEMPLATE_SIZE : pu.lwidth();
  int roiHeight = (isRefTemplate && isRefAbove) ? ARMC_MERGE_TEMPLATE_SIZE : pu.lheight();
  const int picWidth = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
  const int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
  const unsigned int  lcuWidth = pu.cs->slice->getSPS()->getMaxCUWidth();
  int xPred = bv.getHor();
  int yPred = bv.getVer();

  if (isValidBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, lcuWidth)) // not valid bv derived
  {
    return true;
  }
  else
  {
    return false;
  }
#endif
}
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
bool PU::checkIsIBCCandidateValidBi(const PredictionUnit &pu, MotionInfo miNeighbor)
{
  bool ret = checkIsIBCCandidateValid(pu, miNeighbor);
  if (!ret || miNeighbor.interDir == 1)
  {
    return ret;
  }
  Mv mvbak = miNeighbor.mv[REF_PIC_LIST_0];
  miNeighbor.mv[REF_PIC_LIST_0] = miNeighbor.mv[REF_PIC_LIST_1];
  ret = checkIsIBCCandidateValid(pu, miNeighbor);
  miNeighbor.mv[REF_PIC_LIST_0] = mvbak;
  return ret;
}
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
uint32_t PU::checkValidBvPU(const PredictionUnit& pu, ComponentID compID, Mv mv, bool ignoreFracMv, int filterIdx)
{
  return PU::checkValidBv(pu, compID, (int)pu.blocks[compID].width, (int)pu.blocks[compID].height, mv, ignoreFracMv, filterIdx);
}

uint32_t PU::checkValidBv(const PredictionUnit& pu, ComponentID compID, int compWidth, int compHeight, Mv mv, bool ignoreFracMv, int filterIdx
                        , bool isFinalMC
                        , bool checkAllRefValid
)
{
  const int picWidth   = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
  const int picHeight  = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
  const int lcuWidth   = pu.cs->slice->getSPS()->getMaxCUWidth();

  const int szShiftHor = ::getComponentScaleX(compID, pu.chromaFormat);
  const int szShiftVer = ::getComponentScaleY(compID, pu.chromaFormat);
  const int lumaPosX   = pu.blocks[compID].x << szShiftHor;
  const int lumaPosY   = pu.blocks[compID].y << szShiftVer;
  const int lumaWidth  = compWidth  << szShiftHor;
  const int lumaHeight = compHeight << szShiftVer;

  const int bvShiftHor = MV_FRACTIONAL_BITS_INTERNAL + szShiftHor;
  const int bvShiftVer = MV_FRACTIONAL_BITS_INTERNAL + szShiftVer;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  bool fracBvEnabled = pu.cs->sps->getIBCFracFlag() || pu.cs->sps->getUseIntraTMP();
#else
  bool fracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
#endif

  const int xFrac      = fracBvEnabled ? (mv.hor & ((1 << bvShiftHor) - 1)) : 0;
  const int yFrac      = fracBvEnabled ? (mv.ver & ((1 << bvShiftVer) - 1)) : 0;

  if ((!fracBvEnabled || ignoreFracMv) || (xFrac == 0 && yFrac == 0))
  {
    int xLumaBv = (mv.hor >> bvShiftHor) << szShiftHor;
    int yLumaBv = (mv.ver >> bvShiftVer) << szShiftVer;

    return !PU::isValidBv(pu, lumaPosX, lumaPosY, lumaWidth, lumaHeight, picWidth, picHeight, xLumaBv, yLumaBv, lcuWidth, 0, 0, compID)
         ? IBC_BV_INVALID
         : (xFrac != 0 || yFrac != 0 ? IBC_INT_BV_VALID : IBC_BV_VALID);
  }

  int xLumaBv = (mv.hor >> bvShiftHor) << szShiftHor;
  int yLumaBv = (mv.ver >> bvShiftVer) << szShiftVer;
  int xFilterTap = 0;
  int yFilterTap = 0;

  if (compID == COMPONENT_Y)
  {
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_LUMA_IBC;
    xFilterTap    = xFrac == 0 ? 0 : filterTap;
    yFilterTap    = yFrac == 0 ? 0 : filterTap;
  }
  else
  {
#if IF_12TAP
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_CHROMA_6TAP;
#else
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_CHROMA;
#endif
    xFilterTap    = (xFrac == 0 ? 0 : filterTap) << szShiftHor;
    yFilterTap    = (yFrac == 0 ? 0 : filterTap) << szShiftVer;
  }

  if (PU::isValidBv(pu, lumaPosX, lumaPosY, lumaWidth, lumaHeight, picWidth, picHeight, xLumaBv, yLumaBv, lcuWidth, xFilterTap, yFilterTap, compID))
  {
    return IBC_BV_VALID;
  }
  else
  {
    if (isFinalMC)
    {
      return IBC_INT_BV_VALID;
    }
    if (checkAllRefValid)
    {
      return IBC_BV_INVALID;
    }
    return PU::checkValidBv(pu, compID, compWidth, compHeight, mv, true);
  }
}
#endif


#if INTRA_OBMC
bool PU::checkValidBvModeForObmc(const PredictionUnit &pu, const PredictionUnit &puNeighbor, MotionInfo miNeighbor)
{
  bool validBv = miNeighbor.isIBCmot;
#if JVET_AA0070_RRIBC
  validBv &= miNeighbor.rribcFlipType == 0;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  validBv &= checkIsIBCCandidateValidBi(pu, miNeighbor);
#else
  validBv &= checkIsIBCCandidateValid(pu, miNeighbor);
#endif
#if INTRA_TMP && JVET_AD0086_ENHANCED_INTRA_TMP
  validBv &= !puNeighbor.cu->tmpFlmFlag && !puNeighbor.cu->tmpFusionFlag;
#endif
#if JVET_AC0112_IBC_CIIP
  validBv &= !pu.ibcCiipFlag;
#endif
#if JVET_AC0112_IBC_GPM
  validBv &= !pu.ibcGpmFlag;
#endif
  return validBv;
}
#endif

#if JVET_AA0061_IBC_MBVD
void PU::getIbcMbvdMergeCandidates(const PredictionUnit &pu, MergeCtx& mrgCtx, int numValidBv)
{
  int refIdxList0;
  int k;
  int currBaseNum = 0;

  for( k = 0; k < numValidBv; k++ )
  {
    refIdxList0 = mrgCtx.mvFieldNeighbours[k][0].refIdx;

    if( refIdxList0 >= 0 )
    {
      mrgCtx.ibcMbvdBaseBv[currBaseNum][0] = mrgCtx.mvFieldNeighbours[k][0];
      mrgCtx.ibcMbvdBaseBv[currBaseNum][1] = MvField( Mv( 0, 0 ), -1 );
    }

    currBaseNum++;

    if( currBaseNum == IBC_MBVD_BASE_NUM )
    {
      break;
    }
  }
}


#if JVET_AE0169_BIPREDICTIVE_IBC
int32_t PU::getIbcMbvdEstBits(const PredictionUnit &pu, int mmvdMergeCand, int mmvdMergeCand1)
#else
int32_t PU::getIbcMbvdEstBits(const PredictionUnit &pu, unsigned int mmvdMergeCand)
#endif
{
  const int mbvdsPerBase =
                           IBC_MBVD_MAX_REFINE_NUM;
#if JVET_AE0169_BIPREDICTIVE_IBC
  int numCandminus1 = std::min(int(pu.cs->sps->getMaxNumIBCMergeCand()), IBC_MBVD_BASE_NUM) - 1;
  bool bimbvd = mmvdMergeCand1 >= IBC_MRG_MAX_NUM_CANDS;
  if (bimbvd)
  {
    mmvdMergeCand1 -= IBC_MRG_MAX_NUM_CANDS;
    int baseIdx0 = mmvdMergeCand / mbvdsPerBase;
    int baseIdx1 = mmvdMergeCand1 / mbvdsPerBase;
    int baseBits = (numCandminus1 == 0 ? 0 : baseIdx1 + (baseIdx1 == numCandminus1 ? 1: 2));
    baseBits -= (baseIdx0 == numCandminus1) ? 1 : 0;
    int ricePar = 1;
    unsigned int mvpIdx0 = mmvdMergeCand - baseIdx0 * mbvdsPerBase;
    unsigned int mmvdUnaryBits0 = mvpIdx0 >> ricePar;
    const int ibcMbvdSizeEnc0 = IBC_MBVD_SIZE_ENC-((baseIdx0 == baseIdx1) ? 1 : 0);
    int numCandStepMinus1_0 = ((ibcMbvdSizeEnc0+((1<<ricePar)-1)) >> ricePar) - 1;
    unsigned int riceBits0 = ((mmvdUnaryBits0 == numCandStepMinus1_0) && (ibcMbvdSizeEnc0&1)) ? 0 : 1;
    mmvdUnaryBits0 += (mmvdUnaryBits0 == numCandStepMinus1_0) ? 0 : 1;

    unsigned int mvpIdx1 = mmvdMergeCand1- baseIdx1 * mbvdsPerBase;
    if (baseIdx0 == baseIdx1)
    {
      mvpIdx1 -= (mvpIdx0+1);
    }
    unsigned int mmvdUnaryBits1 = mvpIdx1 >> ricePar;
    const int ibcMbvdSizeEnc1 = IBC_MBVD_SIZE_ENC-((baseIdx0 == baseIdx1) ? (mvpIdx0+1) : 0);
    int numCandStepMinus1_1 = ((ibcMbvdSizeEnc1+((1<<ricePar)-1)) >> ricePar) - 1;
    unsigned int riceBits1 = ((mmvdUnaryBits1 == numCandStepMinus1_1) && (ibcMbvdSizeEnc1&1)) ? 0 : 1;
    mmvdUnaryBits1 += (mmvdUnaryBits1 == numCandStepMinus1_1) ? 0 : 1;

    return baseBits + mmvdUnaryBits0 + riceBits0 + mmvdUnaryBits1 + riceBits1;
  }
#endif
  int baseIdx = mmvdMergeCand / mbvdsPerBase;
#if JVET_AE0169_BIPREDICTIVE_IBC
  int baseBits = (numCandminus1 == 0 ? 0 : baseIdx + (baseIdx == numCandminus1 ? 0: 1));
#else
  int baseBits = (IBC_MBVD_BASE_NUM == 1 ? 0 : baseIdx + (baseIdx == IBC_MBVD_BASE_NUM - 1 ? 0: 1));
#endif
  int ricePar = 1;
  unsigned int mvpIdx = mmvdMergeCand;
  mvpIdx -= baseIdx * mbvdsPerBase;
  mvpIdx >>= ricePar;
  int numCandStepMinus1 = (IBC_MBVD_SIZE_ENC >> ricePar) - 1;
  int mmvdUnaryBits = mvpIdx + (mvpIdx == numCandStepMinus1 ? 0 : 1);
#if JVET_AE0169_BIPREDICTIVE_IBC
  int32_t totalBits = baseBits + mmvdUnaryBits + ricePar;
  if (mmvdMergeCand1 >= 0) // mbvd + non-mbvd
  {
    totalBits += mmvdMergeCand1 + 1;
    if (mmvdMergeCand1 == pu.cs->sps->getMaxNumMergeCand() - 1)
    {
      totalBits--;
    }
  }
  return totalBits;
#else
  return baseBits + mmvdUnaryBits + ricePar;
#endif
}
#endif // #if JVET_AA0061_IBC_MBVD

#if MULTI_PASS_DMVR || GPM_BASE_CHANGE
uint32_t PU::getBDMVRMvdThreshold(const PredictionUnit& pu)
{
  uint32_t numPixels = pu.lwidth() * pu.lheight();
  if (numPixels < 64)
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 2;
  }
  else if (numPixels < 256)
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 1;
  }
  else
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 0;
  }
}
#endif

#if GPM_EXTENSION
uint32_t PU::getBiGpmThreshold(const PredictionUnit& pu)
{
  uint32_t numPixels = pu.lwidth() * pu.lheight();

  if (numPixels < 256)
  {
    return 1;
  }
  else
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL);
  }
}

void PU::setGpmDirMode(PredictionUnit& pu)
{
  pu.gpmDirMode = 1;

  bool triggerUni = ( !pu.cs->sps->getUseBiGpm() || (pu.lwidth() * pu.lheight() ) < 256) ? true : false;

  if (triggerUni)
  {
    pu.gpmDirMode = 0;
  }
}

void PU::spanPuMv2DmvrBuffer(const PredictionUnit& pu, Mv* bdmvrSubPuMv0, Mv* bdmvrSubPuMv1)
{
  CHECKD(bdmvrSubPuMv0 == nullptr || bdmvrSubPuMv1 == nullptr, "Error to span PU MV into empty array");

  for (int subPuIdx = 0; subPuIdx < MAX_NUM_SUBCU_DMVR; subPuIdx++)
  {
    bdmvrSubPuMv0[subPuIdx] = pu.mv[0];
    bdmvrSubPuMv1[subPuIdx] = pu.mv[1];
  }
}
#endif

#if GPM_EXTENSION
bool PU::useLargeBlend(const PredictionUnit& pu)
{
  const int blkSizeSmall = pu.lwidth() < pu.lheight() ? pu.lwidth() : pu.lheight();
  return (blkSizeSmall >= GPM_BLENDING_SIZE_THRESHOLD);
}
#endif

void PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    const PredictionUnit &pu, MergeCtx &mrgCtx, int mmvdList, const int &mrgCandIdx
#if GPM_EXTENSION
                               , bool enableTh4Gpm
#endif
)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure &cs  = *pu.cs;
  const Slice &slice         = *pu.cs->slice;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool allowAltModel = true;
#endif
  uint32_t mvdSimilarityThresh = 
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
#if GPM_EXTENSION
                                 enableTh4Gpm ? getBiGpmThreshold(pu) : 
#endif
#endif
                                 1;
#if CMVP
  int blkSizeThresForAddCMVP = 128;
  uint32_t numCmvpCands = (pu.lumaSize().width + pu.lumaSize().height < blkSizeThresForAddCMVP) ? NUM_ADD_CMVP_CANDS : 0;
#endif
  uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumMergeCand();
#if CMVP
  maxNumMergeCand += numCmvpCands;
#endif
  CHECK (maxNumMergeCand > MRG_MAX_NUM_CANDS, "selected maximum number of merge candidate exceeds global limit");

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool  allCandSolidInAbove = true;
#endif
  for (uint32_t ui = 0; ui < maxNumMergeCand; ++ui)
  {
    mrgCtx.bcwIdx[ui]                              = BCW_DEFAULT;
#if JVET_AA0070_RRIBC
    mrgCtx.rribcFlipTypes[ui] = 0;
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtx.ibcLicFlags[ui] = false;
#endif
#if INTER_LIC
    mrgCtx.licFlags[ui] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(ui);
#endif
#if JVET_AG0276_NLIC
    mrgCtx.altLMFlag[ui] = false;
    mrgCtx.altLMParaNeighbours[ui].resetAltLinearModel();
#endif
#endif
    mrgCtx.interDirNeighbours[ui]                  = 0;
    mrgCtx.mvFieldNeighbours[ui][0].refIdx         = NOT_VALID;
    mrgCtx.mvFieldNeighbours[ui][1].refIdx         = NOT_VALID;
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[ui][0] = true;
      mrgCtx.mvSolid[ui][1] = true;
      mrgCtx.mvValid[ui][0] = true;
      mrgCtx.mvValid[ui][1] = true;
      mrgCtx.mvPos[ui][0]   = Position(0, 0);
      mrgCtx.mvPos[ui][1]   = Position(0, 0);
    }
#endif
#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[ui].clear();
#endif
    mrgCtx.useAltHpelIf[ui] = false;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    mrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1)] = REF_PIC_LIST_X;
    mrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1) + 1] = REF_PIC_LIST_X;
#endif
  }

  mrgCtx.numValidMergeCand = maxNumMergeCand;
#if SKIP_ZERO_PAD_CAND
  mrgCtx.numCandToTestEnc = maxNumMergeCand;
#endif
  // compute the location of the current PU
#if AMVP_MERGE_MODE
  int amvpMergeCtxMergeDir = -1;
  RefPicList amvpRefList = REF_PIC_LIST_X;
  bool useAmvpMergeMode = false;
  if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
  {
    mrgCtx.numValidMergeCand = (mrgCandIdx + 1) > maxNumMergeCand ? maxNumMergeCand : (mrgCandIdx + 1);
#if SKIP_ZERO_PAD_CAND
    mrgCtx.numCandToTestEnc = mrgCtx.numValidMergeCand;
#endif
    useAmvpMergeMode = true;
    if (pu.amvpMergeModeFlag[0] == true)
    {
      amvpMergeCtxMergeDir = 1;
      amvpRefList = REF_PIC_LIST_1;
    }
    else
    {
      amvpMergeCtxMergeDir = 2;
      amvpRefList = REF_PIC_LIST_0;
    }
  }
#endif

  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();
  MotionInfo miAbove, miLeft, miAboveLeft, miAboveRight, miBelowLeft;

  // above
  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);

  bool isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && pu.cu != puAbove->cu && CU::isInter(*puAbove->cu)
#if GPM_EXTENSION
    && puAbove->getMotionInfo(posRT.offset(0, -1)).isInter
#endif
    ;

  if (isAvailableB1)
  {
    miAbove = puAbove->getMotionInfo(posRT.offset(0, -1));
#if AMVP_MERGE_MODE
    bool isValidAmMode = checkIsValidMergeMvCand(pu, miAbove.refIdx);
    if (isValidAmMode)
    {
#endif
    // get Inter Dir
    mrgCtx.interDirNeighbours[cnt] = miAbove.interDir;
    mrgCtx.useAltHpelIf[cnt] = miAbove.useAltHpelIf;
#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[cnt] = puAbove->addHypData;
#endif
    // get Mv from Above
    mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
#if INTER_LIC
#if JVET_AG0276_NLIC
    mrgCtx.licFlags[cnt] = miAbove.usesLIC || (puAbove->cu->altLMFlag && slice.getUseLIC());
#else
    mrgCtx.licFlags[cnt] = miAbove.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.loadLICParamFromPu(puAbove, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
    mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
    for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
    {
      if (l != REF_PIC_LIST_0 && !slice.isInterB())
      {
        continue;
      }

      mrgCtx.mvFieldNeighbours[cnt][l].setMvField(miAbove.mv[l], miAbove.refIdx[l]);

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Position pos = puAbove->lumaPos();
        mrgCtx.mvPos[cnt][l]   = pos;
        mrgCtx.mvSolid[cnt][l] = cs.isClean(pos, pu.chType);
        mrgCtx.mvValid[cnt][l] = cs.isClean(pu.Y().bottomRight(), miAbove.mv[l], l, miAbove.refIdx[l]);
      }
#endif
    }
#if AMVP_MERGE_MODE
    if (useAmvpMergeMode)
    {
      mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
      mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
    }
#endif
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
    if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
    {
#endif
      if (mrgCandIdx == cnt)
      {
        return;
      }
      cnt++;

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
    }
#if INTER_LIC
    else
    {
      mrgCtx.initMrgCand(cnt);
    }
#endif
#endif
#if AMVP_MERGE_MODE
    } // if (isValidAmMode)
#endif
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    return;
  }

  //left
  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);

  const bool isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && pu.cu != puLeft->cu && CU::isInter(*puLeft->cu)
#if GPM_EXTENSION
    && puLeft->getMotionInfo(posLB.offset(-1, 0)).isInter
#endif
    ;

  if (isAvailableA1)
  {
    miLeft = puLeft->getMotionInfo(posLB.offset(-1, 0));
#if AMVP_MERGE_MODE
    bool isValidAmMode = checkIsValidMergeMvCand(pu, miLeft.refIdx);
    if (isValidAmMode && (!isAvailableB1 || (miAbove != miLeft)))
#else
    if (!isAvailableB1 || (miAbove != miLeft))
#endif
    {
      // get Inter Dir
      mrgCtx.interDirNeighbours[cnt] = miLeft.interDir;
      mrgCtx.useAltHpelIf[cnt]       = miLeft.useAltHpelIf;
      mrgCtx.bcwIdx[cnt]             = (mrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt] = puLeft->addHypData;
#endif
#if INTER_LIC
#if JVET_AG0276_NLIC
      mrgCtx.licFlags[cnt] = miLeft.usesLIC || (puLeft->cu->altLMFlag && slice.getUseLIC());
#else
      mrgCtx.licFlags[cnt] = miLeft.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.loadLICParamFromPu(puLeft, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
      mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
      // get Mv from Left
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Position pos = puLeft->lumaPos();
        mrgCtx.mvPos[cnt][0]   = pos;
        mrgCtx.mvSolid[cnt][0] = cs.isClean(pos, pu.chType);
        mrgCtx.mvValid[cnt][0] = cs.isClean(pu.Y().bottomRight(), miLeft.mv[0], REF_PIC_LIST_0, miLeft.refIdx[0]);
      }
#endif

      if (slice.isInterB())
      {
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          Position pos = puLeft->lumaPos();
          mrgCtx.mvPos[cnt][1]   = pos;
          mrgCtx.mvSolid[cnt][1] = cs.isClean(pos, pu.chType);
          mrgCtx.mvValid[cnt][1] = cs.isClean(pu.Y().bottomRight(), miLeft.mv[1], REF_PIC_LIST_1, miLeft.refIdx[1]);
        }
#endif
      }
#if AMVP_MERGE_MODE
      if (useAmvpMergeMode)
      {
        mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
        mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
      }
#endif
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      if(!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
      {
#endif
        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      }
#if INTER_LIC
      else
      {
        mrgCtx.initMrgCand(cnt);
      }
#endif
#endif
    }
  }

  // early termination
  if( cnt == maxNumMergeCand )
  {
    return;
  }

  // above right
  const PredictionUnit *puAboveRight = cs.getPURestricted( posRT.offset( 1, -1 ), pu, pu.chType );

  bool isAvailableB0 = puAboveRight && isDiffMER( pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter( *puAboveRight->cu )
#if GPM_EXTENSION
    && puAboveRight->getMotionInfo(posRT.offset(1, -1)).isInter
#endif
    ;

  if( isAvailableB0 )
  {
    miAboveRight = puAboveRight->getMotionInfo( posRT.offset( 1, -1 ) );
#if AMVP_MERGE_MODE
    bool isValidAmMode = checkIsValidMergeMvCand(pu, miAboveRight.refIdx);
    if (isValidAmMode && (!isAvailableB1 || (miAbove != miAboveRight)))
#else
    if( !isAvailableB1 || ( miAbove != miAboveRight ) )
#endif
    {

      // get Inter Dir
      mrgCtx.interDirNeighbours[cnt] = miAboveRight.interDir;
      mrgCtx.useAltHpelIf[cnt] = miAboveRight.useAltHpelIf;
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt] = puAboveRight->addHypData;
#endif
      // get Mv from Above-right
      mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
#if INTER_LIC
#if JVET_AG0276_NLIC
      mrgCtx.licFlags[cnt] = miAboveRight.usesLIC || (puAboveRight->cu->altLMFlag && slice.getUseLIC());
#else
      mrgCtx.licFlags[cnt] = miAboveRight.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.loadLICParamFromPu(puAboveRight, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
      mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Position pos = puAboveRight->lumaPos();
        mrgCtx.mvPos[cnt][0]   = pos;
        mrgCtx.mvSolid[cnt][0] = cs.isClean(pos, pu.chType);
        mrgCtx.mvValid[cnt][0] =
          cs.isClean(pu.Y().bottomRight(), miAboveRight.mv[0], REF_PIC_LIST_0, miAboveRight.refIdx[0]);
      }
#endif

      if( slice.isInterB() )
      {
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveRight.mv[1], miAboveRight.refIdx[1]);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          Position pos = puAboveRight->lumaPos();
          mrgCtx.mvPos[cnt][1]   = pos;
          mrgCtx.mvSolid[cnt][1] = cs.isClean(pos, pu.chType);
          mrgCtx.mvValid[cnt][1] =
            cs.isClean(pu.Y().bottomRight(), miAboveRight.mv[1], REF_PIC_LIST_1, miAboveRight.refIdx[1]);
        }
#endif
      }
#if AMVP_MERGE_MODE
      if (useAmvpMergeMode)
      {
        mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
        mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
      }
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
      {
#endif
        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      }
#if INTER_LIC
      else
      {
        mrgCtx.initMrgCand(cnt);
      }
#endif
#endif
    }
  }
  // early termination
  if( cnt == maxNumMergeCand )
  {
    return;
  }

  //left bottom
  const PredictionUnit *puLeftBottom = cs.getPURestricted( posLB.offset( -1, 1 ), pu, pu.chType );

  bool isAvailableA0 = puLeftBottom && isDiffMER( pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter( *puLeftBottom->cu )
#if GPM_EXTENSION
    && puLeftBottom->getMotionInfo(posLB.offset(-1, 1)).isInter
#endif
    ;

  if( isAvailableA0 )
  {
    miBelowLeft = puLeftBottom->getMotionInfo( posLB.offset( -1, 1 ) );
#if AMVP_MERGE_MODE
    bool isValidAmMode = checkIsValidMergeMvCand(pu, miBelowLeft.refIdx);
    if (isValidAmMode && (!isAvailableA1 || (miBelowLeft != miLeft)))
#else
    if( !isAvailableA1 || ( miBelowLeft != miLeft ) )
#endif
    {
      // get Inter Dir
      mrgCtx.interDirNeighbours[cnt] = miBelowLeft.interDir;
      mrgCtx.useAltHpelIf[cnt]       = miBelowLeft.useAltHpelIf;
      mrgCtx.bcwIdx[cnt]             = (mrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt] =  puLeftBottom->addHypData;
#endif
#if INTER_LIC
#if JVET_AG0276_NLIC
      mrgCtx.licFlags[cnt] = miBelowLeft.usesLIC || (puLeftBottom->cu->altLMFlag && slice.getUseLIC());
#else
      mrgCtx.licFlags[cnt] = miBelowLeft.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.loadLICParamFromPu(puLeftBottom, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
      mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
      // get Mv from Bottom-Left
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Position pos = puLeftBottom->lumaPos();
        mrgCtx.mvPos[cnt][0]   = pos;
        mrgCtx.mvSolid[cnt][0] = cs.isClean(pos, pu.chType);
        mrgCtx.mvValid[cnt][0] =
          cs.isClean(pu.Y().bottomRight(), miBelowLeft.mv[0], REF_PIC_LIST_0, miBelowLeft.refIdx[0]);
      }
#endif

      if( slice.isInterB() )
      {
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miBelowLeft.mv[1], miBelowLeft.refIdx[1]);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          Position pos = puLeftBottom->lumaPos();
          mrgCtx.mvPos[cnt][1]   = pos;
          mrgCtx.mvSolid[cnt][1] = cs.isClean(pos, pu.chType);
          mrgCtx.mvValid[cnt][1] =
            cs.isClean(pu.Y().bottomRight(), miBelowLeft.mv[1], REF_PIC_LIST_1, miBelowLeft.refIdx[1]);
        }
#endif
      }
#if AMVP_MERGE_MODE
      if (useAmvpMergeMode)
      {
        mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
        mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
      }
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
      {
#endif
        if (mrgCandIdx == cnt)
        {
          return;
        }
        cnt++;
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
      }
#if INTER_LIC
      else
      {
        mrgCtx.initMrgCand(cnt);
      }
#endif
#endif
    }
  }
  // early termination
  if( cnt == maxNumMergeCand )
  {
    return;
  }

  // above left
  if ( cnt < 4 )
  {
    const PredictionUnit *puAboveLeft = cs.getPURestricted( posLT.offset( -1, -1 ), pu, pu.chType );

    bool isAvailableB2 = puAboveLeft && isDiffMER( pu.lumaPos(), posLT.offset(-1, -1), plevel ) && CU::isInter( *puAboveLeft->cu )
#if GPM_EXTENSION
    && puAboveLeft->getMotionInfo(posLT.offset(-1, -1)).isInter
#endif
      ;

    if( isAvailableB2 )
    {
      miAboveLeft = puAboveLeft->getMotionInfo( posLT.offset( -1, -1 ) );
#if AMVP_MERGE_MODE
      bool isValidAmMode = checkIsValidMergeMvCand(pu, miAboveLeft.refIdx);
      if (isValidAmMode && (!isAvailableA1 || (miLeft != miAboveLeft)) && (!isAvailableB1 || (miAbove != miAboveLeft)))
#else
      if( ( !isAvailableA1 || ( miLeft != miAboveLeft ) ) && ( !isAvailableB1 || ( miAbove != miAboveLeft ) ) )
#endif
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miAboveLeft.interDir;
        mrgCtx.useAltHpelIf[cnt]       = miAboveLeft.useAltHpelIf;
        mrgCtx.bcwIdx[cnt]             = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
#if MULTI_HYP_PRED
        mrgCtx.addHypNeighbours[cnt] = puAboveLeft->addHypData;
#endif
#if INTER_LIC
#if JVET_AG0276_NLIC
        mrgCtx.licFlags[cnt] = miAboveLeft.usesLIC || (puAboveLeft->cu->altLMFlag && slice.getUseLIC());
#else
        mrgCtx.licFlags[cnt] = miAboveLeft.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        mrgCtx.loadLICParamFromPu(puAboveLeft, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
        mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
        // get Mv from Above-Left
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          Position pos = puAboveLeft->lumaPos();
          mrgCtx.mvPos[cnt][0]   = pos;
          mrgCtx.mvSolid[cnt][0] = cs.isClean(pos, pu.chType);
          mrgCtx.mvValid[cnt][0] =
            cs.isClean(pu.Y().bottomRight(), miAboveLeft.mv[0], REF_PIC_LIST_0, miAboveLeft.refIdx[0]);
        }
#endif

        if( slice.isInterB() )
        {
          mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveLeft.mv[1], miAboveLeft.refIdx[1]);
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            Position pos = puAboveLeft->lumaPos();
            mrgCtx.mvPos[cnt][1]   = pos;
            mrgCtx.mvSolid[cnt][1] = cs.isClean(pos, pu.chType);
            mrgCtx.mvValid[cnt][1] =
              cs.isClean(pu.Y().bottomRight(), miAboveLeft.mv[1], REF_PIC_LIST_1, miAboveLeft.refIdx[1]);
          }
#endif
        }
#if AMVP_MERGE_MODE
        if (useAmvpMergeMode)
        {
          mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
          mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
        }
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
    }
  }
  // early termination
  if (cnt == maxNumMergeCand)
  {
    return;
  }

#if INTER_RM_SIZE_CONSTRAINTS
  if (slice.getPicHeader()->getEnableTMVPFlag())
#else
  if (slice.getPicHeader()->getEnableTMVPFlag() && (pu.lumaSize().width + pu.lumaSize().height > 12))
#endif
  {
    //>> MTK colocated-RightBottom
    // offset the pos to be sure to "point" to the same position the uiAbsPartIdx would've pointed to
    Position posRB = pu.Y().bottomRight().offset( -3, -3 );
    const PreCalcValues& pcv = *cs.pcv;
#if GDR_ENABLED
    bool posC0inCurPicSolid = true;
    bool posC1inCurPicSolid = true;
    bool posC0inRefPicSolid = true;
    bool posC1inRefPicSolid = true;
#endif

    Position posC0;
    Position posC1 = pu.Y().center();
    bool C0Avail = false;
    bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
    const SubPic& curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
    if (curSubPic.getTreatedAsPicFlag())
    {
      boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
                      (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
    }
    if (boundaryCond)
    {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
      int posYInCtu = posRB.y & pcv.maxCUHeightMask;
      if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
      {
        posC0 = posRB.offset(4, 4);
        C0Avail = true;
      }
    }

    Mv        cColMv;
    int       refIdx      = 0;
    int       dir         = 0;
    unsigned  arrayAddr   = cnt;
    bool      existMV     = (C0Avail && getColocatedMVP(pu, REF_PIC_LIST_0, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
        , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        , &refineTmvpFirstPassParams
#endif
        ))
                   || getColocatedMVP(pu, REF_PIC_LIST_0, posC1, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
                       , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                       , &refineTmvpFirstPassParams
#endif
                       );
    if (existMV)
    {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
      {
        int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
        refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
          , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
          &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
          refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
      }
#endif
      dir     |= 1;
      mrgCtx.mvFieldNeighbours[arrayAddr][0].setMvField(cColMv, refIdx);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
        Mv ccMv;

        posC0inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
        posC1inCurPicSolid = cs.isClean(posC1, ChannelType::LUMA);
        posC0inRefPicSolid = cs.isClean(posC0, REF_PIC_LIST_0, refIdx);
        posC1inRefPicSolid = cs.isClean(posC1, REF_PIC_LIST_0, refIdx);

#if JVET_Y0134_TMVP_REFPIC
        refIdx = 0;
#endif
        bool isMVP0exist = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_0, posC0, ccMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
            , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            );
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , ccMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif

        Position pos = isMVP0exist ? posC0 : posC1;
        mrgCtx.mvPos[arrayAddr][0] = pos;
        mrgCtx.mvSolid[arrayAddr][0] =
          isMVP0exist ? (posC0inCurPicSolid && posC0inRefPicSolid) : (posC1inCurPicSolid && posC1inRefPicSolid);
        mrgCtx.mvValid[arrayAddr][0] = cs.isClean(pu.Y().bottomRight(), ccMv, REF_PIC_LIST_0, refIdx);
      }
#endif
    }

    if (slice.isInterB())
    {
#if JVET_Y0134_TMVP_REFPIC
      refIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
      existMV = (C0Avail && getColocatedMVP(pu, REF_PIC_LIST_1, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
          , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          ))
                || getColocatedMVP(pu, REF_PIC_LIST_1, posC1, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
                    , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                    , &refineTmvpFirstPassParams
#endif
                    );
      if (existMV)
      {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif
        dir     |= 2;
        mrgCtx.mvFieldNeighbours[arrayAddr][1].setMvField(cColMv, refIdx);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          Mv ccMv;

          posC0inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
          posC1inCurPicSolid = cs.isClean(posC1, ChannelType::LUMA);
          posC0inRefPicSolid = cs.isClean(posC0, REF_PIC_LIST_1, refIdx);
          posC1inRefPicSolid = cs.isClean(posC1, REF_PIC_LIST_1, refIdx);

#if JVET_Y0134_TMVP_REFPIC
          refIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
          bool isMVP0exist = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_1, posC0, ccMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
              , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif
              );
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
          {
            int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
            refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
              , ccMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
              &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
              refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
          }
#endif

          Position pos = isMVP0exist ? posC0 : posC1;
          mrgCtx.mvPos[arrayAddr][1] = pos;
          mrgCtx.mvSolid[arrayAddr][1] =
            isMVP0exist ? (posC0inCurPicSolid && posC0inRefPicSolid) : (posC1inCurPicSolid && posC1inRefPicSolid);
          mrgCtx.mvValid[arrayAddr][1] = cs.isClean(pu.Y().bottomRight(), ccMv, REF_PIC_LIST_1, refIdx);
        }
#endif
      }
    }

#if AMVP_MERGE_MODE
    int8_t tempRefIdx[2] = { mrgCtx.mvFieldNeighbours[arrayAddr][0].refIdx, mrgCtx.mvFieldNeighbours[arrayAddr][1].refIdx };
    bool isValidAmMode = checkIsValidMergeMvCand(pu, tempRefIdx);
    if (isValidAmMode && (dir != 0))
#else
    if( dir != 0 )
#endif
    {
      bool addTMvp = true;
      if( addTMvp )
      {
        mrgCtx.interDirNeighbours[arrayAddr] = dir;
        mrgCtx.bcwIdx[arrayAddr]             = BCW_DEFAULT;
#if INTER_LIC
        mrgCtx.licFlags[arrayAddr] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        mrgCtx.setDefaultLICParamToCtx(arrayAddr);
#endif
#endif
        mrgCtx.useAltHpelIf[arrayAddr]       = false;
#if MULTI_HYP_PRED
        mrgCtx.addHypNeighbours[arrayAddr].clear();
#endif
#if AMVP_MERGE_MODE
        if (useAmvpMergeMode)
        {
          mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
          mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
        }
#endif
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
    }
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    return;
  }
#if NON_ADJACENT_MRG_CAND
  MotionInfo miNeighbor;
  int offsetX = 0;
  int offsetY = 0;
  const int iNACANDIDATE_NUM[4] = { 3, 5, 5, 5 };
  const int idxMap[4][5] = { { 0, 1, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 } };
#if CMVP
  for (int iDistanceIndex = 0; iDistanceIndex < NADISTANCE_LEVEL && cnt < maxNumMergeCand - numCmvpCands - 1; iDistanceIndex++)
#else
  for (int iDistanceIndex = 0; iDistanceIndex < NADISTANCE_LEVEL && cnt < maxNumMergeCand - 1; iDistanceIndex++)
#endif
  {
    const int iNADistanceHor = pu.Y().width * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);
#if CMVP
    for (int NASPIdx = 0; NASPIdx < iNACANDIDATE_NUM[iDistanceIndex] && cnt < maxNumMergeCand - numCmvpCands - 1; NASPIdx++)
#else
    for (int NASPIdx = 0; NASPIdx < iNACANDIDATE_NUM[iDistanceIndex] && cnt < maxNumMergeCand - 1; NASPIdx++)
#endif
    {
      switch (idxMap[iDistanceIndex][NASPIdx])
    
      {
      case 0:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = pu.Y().width + iNADistanceHor - 1; offsetY = -iNADistanceVer - 1; break;
      case 2:offsetX = pu.Y().width >> 1;   offsetY = -iNADistanceVer - 1;    break;
      case 3:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height >> 1; break; 
      case 4:offsetX = -iNADistanceHor - 1; offsetY = -iNADistanceVer - 1;    break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER( pu.lumaPos(), posLT.offset( offsetX, offsetY ) , plevel) && CU::isInter(*puNonAdjacent->cu)
#if GPM_EXTENSION
        && puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY)).isInter
#endif
        ;

      if (isAvailableNonAdjacent)
      {
        miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));
#if AMVP_MERGE_MODE
        bool isValidAmMode = checkIsValidMergeMvCand(pu, miNeighbor.refIdx);
        if (isValidAmMode)
        {
#endif
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
        // get Mv from Above-Left
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
        mrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
#if MULTI_HYP_PRED
        mrgCtx.addHypNeighbours[cnt] = puNonAdjacent->addHypData;
#endif
        // get Mv from Above-right
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#if INTER_LIC
#if JVET_AG0276_NLIC
        mrgCtx.licFlags[cnt] = miNeighbor.usesLIC || (puNonAdjacent->cu->altLMFlag && slice.getUseLIC());
#else
        mrgCtx.licFlags[cnt] = miNeighbor.usesLIC;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        mrgCtx.loadLICParamFromPu(puNonAdjacent, cnt, allowAltModel, mrgCtx.licFlags[cnt]);
        mrgCtx.licInheritPara[cnt] = false;
#endif
#endif
        if (slice.isInterB())
        {
          mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
        }
#if AMVP_MERGE_MODE
        if (useAmvpMergeMode)
        {
          mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
          mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
        }
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
#endif
        {
          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#if AMVP_MERGE_MODE
        } // if (isValidAmMode)
#endif
      }
    }
  }
#endif

  int maxNumMergeCandMin1 = maxNumMergeCand - 1;
#if CMVP
  if (cnt < (maxNumMergeCandMin1 - numCmvpCands))
#else
  if (cnt < maxNumMergeCandMin1)
#endif
  {
#if !IBC_ARMC_TM
    bool isGt4x4 = true;
#endif
#if GDR_ENABLED
    allCandSolidInAbove = true;
#endif
  bool found = addMergeHmvpCand(cs, mrgCtx, mrgCandIdx
                              , maxNumMergeCandMin1
#if CMVP
                                - numCmvpCands
#endif
                              , cnt, isAvailableA1, miLeft, isAvailableB1, miAbove
#if !IBC_ARMC_TM
                              , CU::isIBC(*pu.cu), isGt4x4
#endif
#if GDR_ENABLED || IBC_LIST_MODIFY
                              , pu
#if GDR_ENABLED
                              , allCandSolidInAbove
#endif
#endif
                              , mvdSimilarityThresh);

    if (found)
    {
      return;
    }
#if JVET_AI0183_MVP_EXTENSION
    if (cnt < maxNumMergeCandMin1 && pu.cs->slice->getSliceType() == B_SLICE && pu.cs->slice->getCheckLDC() == false
#if TODO_sps_config
        && pu.cs->slice->getSPS()->getConfigScaledMvExtBiTmvp() == true
#endif
        )
    {
      IntersectingMvData intersectingMvData;
      pu.cu->slice->getPuIntersectingMv(pu.lumaPos(), pu.lumaSize(), &intersectingMvData);
      int8_t ictIndex = 0;
      while (cnt < maxNumMergeCandMin1 && ictIndex < intersectingMvData.intersectingNr)
      {
        mrgCtx.initMrgCand(cnt);
        mrgCtx.interDirNeighbours [cnt] = 3;
        mrgCtx.mvFieldNeighbours  [cnt][0].setMvField(intersectingMvData.intersectingMv[ictIndex][0], intersectingMvData.intersectingRefIdx[ictIndex][0]);
        mrgCtx.mvFieldNeighbours  [cnt][1].setMvField(intersectingMvData.intersectingMv[ictIndex][1], intersectingMvData.intersectingRefIdx[ictIndex][1]);
        int8_t ictRefIdx[2] = { intersectingMvData.intersectingRefIdx[ictIndex][0], intersectingMvData.intersectingRefIdx[ictIndex][1] };
        bool isValidAmMode = checkIsValidMergeMvCand(pu, ictRefIdx);
        if (mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh) == false && isValidAmMode)
        {
          if (useAmvpMergeMode)
          {
            mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
            mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
          }
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
#if SKIP_ZERO_PAD_CAND
            mrgCtx.numCandToTestEnc = cnt + 1;
#endif
            return;
          }
          cnt++;
          if (cnt == maxNumMergeCand)
          {
            mrgCtx.numValidMergeCand = cnt;
#if SKIP_ZERO_PAD_CAND
            mrgCtx.numCandToTestEnc = cnt;
#endif
            return;
          }
        }
        ictIndex++;
      }
    }
#endif
  }
#if CMVP 
  int checkNum = cnt;
  if (cnt < maxNumMergeCandMin1)
  {
    if (slice.getPicHeader()->getEnableTMVPFlag())
    {
      const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
      const unsigned mask = ~(scale - 1);
      const Position basePos[5] = { pu.Y().center(), pu.Y().topLeft(), pu.Y().topRight(), pu.Y().bottomLeft(), pu.Y().bottomRight() };
      const SubPic &curSubPic = pu.cs->pps->getSubPicFromPos(pu.lumaPos());

      for (int mergeIdx = 0; mergeIdx < checkNum && cnt < maxNumMergeCandMin1; mergeIdx++)
      {
        for (int list = 0; list < NUM_REF_PIC_LIST_01 && cnt < maxNumMergeCandMin1; list++)
        {
          if (!(mrgCtx.interDirNeighbours[mergeIdx] & (1 << list)))
          {
            continue;
          }

          MvField& mvField = mrgCtx.mvFieldNeighbours[mergeIdx][list];
          Mv cMv = mvField.mv;
          cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
          const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

          if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
          {
            continue;
          }

          for (const auto& pos : basePos)
          {
            Position posCand(pos.x + cMv.getHor(), pos.y + cMv.getVer());
            posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
            posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
            posCand.x = posCand.x & mask;
            posCand.y = posCand.y & mask;

            // Check the position of colocated block is within a subpicture
            if (curSubPic.getTreatedAsPicFlag())
            {
              if (!curSubPic.isContainingPos(posCand))
              {
                continue;
              }
            }
            const MotionInfo miCascaded = pColPic->cs->getMotionInfo(posCand);

#if JVET_AA0070_RRIBC
            if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
            if (!miCascaded.isInter)
#endif
            {
              continue;
            }

            int interDir = 0;
            int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
            Mv chainedMv[NUM_REF_PIC_LIST_01];
            chainedMv[REF_PIC_LIST_0].setZero();
            chainedMv[REF_PIC_LIST_1].setZero();

            const Slice *pColSlice = nullptr;
            for (const auto s : pColPic->slices)
            {
              if (s->getIndependentSliceIdx() == miCascaded.sliceIdx)
              {
                pColSlice = s;
                break;
              }
            }
            CHECK(pColSlice == nullptr, "Slice segment not found");

            for (int colList = 0; colList < 2; colList++)
            {

              if (miCascaded.interDir&(1 << colList))
              {
                const int* chainedRefIdxList = slice.getChainedRefIdx(RefPicList(list), mvField.refIdx, RefPicList(colList), miCascaded.refIdx[colList]);

                int curList = -1;
                int8_t curRefIdx = -1;
                if (miCascaded.isIBCmot)
                {
                  if (chainedRefIdx[list] < 0)
                  {
                    curList = list;
                    curRefIdx = mvField.refIdx;
                  }
                  else // BiPredictive IBC
                  {
                    int l = 1 - list;
                    curList = l;
                    curRefIdx = chainedRefIdxList[l];
                  }
                }
                else
                {
                  for (int l = 0; l < (slice.isInterB() ? 2 : 1) && curRefIdx < 0; l++)
                  {
                    if (interDir&(1 << l))
                    {
                      continue;
                    }
                    curList = l;
                    curRefIdx = chainedRefIdxList[l];
                  }
                }
                if (curRefIdx >= 0)
                {
                  CHECK(interDir&(1 << curList), "Already use list");
                  interDir |= 1 << curList;
                  chainedRefIdx[curList] = curRefIdx;
                  chainedMv[curList] = mvField.mv + miCascaded.mv[colList];
                  if (!slice.isInterB())
                  {
                    break;
                  }
                }
              }
            }
            if (interDir == 0)
            {
              continue;
            }

#if AMVP_MERGE_MODE
            bool isValidAmMode = checkIsValidMergeMvCand(pu, chainedRefIdx);
            if (isValidAmMode)
            {
#endif
              mrgCtx.interDirNeighbours[cnt] = interDir;
              mrgCtx.mvFieldNeighbours[cnt][0].setMvField(chainedMv[0], chainedRefIdx[0]);
#if GDR_ENABLED
              if (isEncodeGdrClean)
              {
                mrgCtx.mvValid[cnt][0] = cs.isClean(pu.Y().bottomRight(), chainedMv[0], REF_PIC_LIST_0, chainedRefIdx[0]);
              }
#endif
              if (slice.isInterB())
              {
                mrgCtx.mvFieldNeighbours[cnt][1].setMvField(chainedMv[1], chainedRefIdx[1]);
#if MULTI_HYP_PRED
                mrgCtx.addHypNeighbours[cnt].clear();
#endif
#if GDR_ENABLED
                if (isEncodeGdrClean)
                {
                  mrgCtx.mvValid[cnt][1] = cs.isClean(pu.Y().bottomRight(), chainedMv[1], REF_PIC_LIST_1, chainedRefIdx[1]);
                }
#endif
              }

#if AMVP_MERGE_MODE
              if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
              {
                mrgCtx.interDirNeighbours[cnt] = pu.amvpMergeModeFlag[0] ? 1 : 2;
                mrgCtx.mvFieldNeighbours[cnt][(pu.amvpMergeModeFlag[0] ? 1 : 0)].setMvField(Mv(), -1);
              }
#endif

              mrgCtx.useAltHpelIf[cnt] = false;
#if INTER_LIC
              mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
              mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
              mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if JVET_AA0070_RRIBC
              mrgCtx.rribcFlipTypes[cnt] = 0;
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
              if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
#endif
              {
                if (mrgCandIdx == cnt)
                {
                  return;
                }
                cnt++;
                if (cnt == maxNumMergeCandMin1)
                {
                  break;
                }
              }
#if INTER_LIC
              else
              {
                mrgCtx.initMrgCand(cnt);
              }
#endif
#if AMVP_MERGE_MODE
            } // if (isValidAmMode)
#endif
          }
        }
      }
    }
  }
#endif

  // pairwise-average candidates
  {
    if (cnt > 1 && cnt < maxNumMergeCand)
    {
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(0, 0), NOT_VALID);
      mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(0, 0), NOT_VALID);
      // calculate average MV for L0 and L1 seperately
      unsigned char interDir = 0;

      mrgCtx.useAltHpelIf[cnt] = (mrgCtx.useAltHpelIf[0] == mrgCtx.useAltHpelIf[1]) ? mrgCtx.useAltHpelIf[0] : false;
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt].clear();
#endif
      for( int refListId = 0; refListId < (slice.isInterB() ? 2 : 1); refListId++ )
      {
        const short refIdxI = mrgCtx.mvFieldNeighbours[0][refListId].refIdx;
        const short refIdxJ = mrgCtx.mvFieldNeighbours[1][refListId].refIdx;

#if GDR_ENABLED
        // GDR: Pairwise average candidate
        bool mvISolid = isEncodeGdrClean ? mrgCtx.mvSolid[0][refListId] : true;
        bool mvJSolid = isEncodeGdrClean ? mrgCtx.mvSolid[1][refListId] : true;
        bool mvSolid = true;
#endif
        // both MVs are invalid, skip
        if( (refIdxI == NOT_VALID) && (refIdxJ == NOT_VALID) )
        {
          continue;
        }

        interDir += 1 << refListId;
        // both MVs are valid, average these two MVs
        if( (refIdxI != NOT_VALID) && (refIdxJ != NOT_VALID) )
        {
          const Mv &mvI = mrgCtx.mvFieldNeighbours[0][refListId].mv;
          const Mv &mvJ = mrgCtx.mvFieldNeighbours[1][refListId].mv;

          // average two MVs
          Mv avgMv = mvI;
          avgMv += mvJ;
          avgMv >>= 1;

          mrgCtx.mvFieldNeighbours[cnt][refListId].setMvField(avgMv, refIdxI);
#if INTER_LIC
          mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if GDR_ENABLED
          // GDR: Pairwise single I,J candidate
          if (isEncodeGdrClean)
          {
            mvSolid = mvISolid & mvJSolid & allCandSolidInAbove;

            mrgCtx.mvPos[cnt][refListId]   = Position(0, 0);
            mrgCtx.mvSolid[cnt][refListId] = mvSolid;
            mrgCtx.mvValid[cnt][refListId] = cs.isClean(pu.Y().bottomRight(), avgMv, (RefPicList) refListId, refIdxI);
            allCandSolidInAbove &= mvSolid;
          }
#endif
        }
        // only one MV is valid, take the only one MV
        else if( refIdxI != NOT_VALID )
        {
          Mv singleMv = mrgCtx.mvFieldNeighbours[0][refListId].mv;
          mrgCtx.mvFieldNeighbours[cnt][refListId].setMvField(singleMv, refIdxI);
#if INTER_LIC
          mrgCtx.licFlags[cnt] |= mrgCtx.licFlags[0];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if GDR_ENABLED
          // GDR: Pairwise single I,J candidate
          if (isEncodeGdrClean)
          {
            mvSolid = mvISolid && allCandSolidInAbove;

            mrgCtx.mvPos[cnt][refListId]   = Position(0, 0);
            mrgCtx.mvSolid[cnt][refListId] = mvSolid;
            mrgCtx.mvValid[cnt][refListId] =
              cs.isClean(pu.Y().bottomRight(), singleMv, (RefPicList) refListId, refIdxI);
            allCandSolidInAbove &= mvSolid;
          }
#endif
        }
        else if( refIdxJ != NOT_VALID )
        {
          Mv singleMv = mrgCtx.mvFieldNeighbours[1][refListId].mv;
          mrgCtx.mvFieldNeighbours[cnt][refListId].setMvField(singleMv, refIdxJ);
#if INTER_LIC
          mrgCtx.licFlags[cnt] |= mrgCtx.licFlags[1];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if GDR_ENABLED
          // GDR: Pairwise single I,J candidate
          if (isEncodeGdrClean)
          {
            mvSolid = mvJSolid && allCandSolidInAbove;

            mrgCtx.mvPos[cnt][refListId]   = Position(0, 0);
            mrgCtx.mvSolid[cnt][refListId] = mvSolid;
            mrgCtx.mvValid[cnt][refListId] =
              cs.isClean(pu.Y().bottomRight(), singleMv, (RefPicList) refListId, refIdxJ);
            allCandSolidInAbove &= mvSolid;
          }
#endif
        }
      }

      mrgCtx.interDirNeighbours[cnt] = interDir;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
      if( interDir > 0 )
      {
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
        {
#endif
          cnt++;      
#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
    }

    // early termination
    if( cnt == maxNumMergeCand )
    {
      return;
    }
  }
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
  if (addMergeHMVPCandFromAffModel(pu, mrgCtx, mrgCandIdx, cnt
#if GPM_EXTENSION
                                   ,
                                   mvdSimilarityThresh
#endif
                                   ))
  {
    return;
  }
#endif
#if CMVP
  if (cnt != maxNumMergeCand)
  {
    if (slice.getPicHeader()->getEnableTMVPFlag() && (pu.lumaSize().width + pu.lumaSize().height < blkSizeThresForAddCMVP))
    {
      const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
      const unsigned mask = ~(scale - 1);

      const Position basePos = pu.Y().center();
      const SubPic& curSubPic = pu.cs->pps->getSubPicFromPos(pu.lumaPos());
      int cntEnd = cnt;
      for (int mergeIndex = checkNum; mergeIndex < cntEnd && cnt < maxNumMergeCand; mergeIndex++)
      {
        for (int list = 0; list < NUM_REF_PIC_LIST_01 && cnt < maxNumMergeCand; list++)
        {
          if (!(mrgCtx.interDirNeighbours[mergeIndex] & (1 << list)))
          {
            continue;
          }

          MvField& mvField = mrgCtx.mvFieldNeighbours[mergeIndex][list];
          Mv cMv = mvField.mv;
          cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
          const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

          if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
          {
            continue;
          }

          Position posCand(basePos.x + cMv.getHor(), basePos.y + cMv.getVer());
          posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
          posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
          posCand.x = posCand.x & mask;
          posCand.y = posCand.y & mask;

          // Check the position of colocated block is within a subpicture
          if (curSubPic.getTreatedAsPicFlag())
          {
            if (!curSubPic.isContainingPos(posCand))
            {
              continue;
            }
          }

          const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);
#if JVET_AA0070_RRIBC
          if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
          if (!miCascaded.isInter)
#endif
          {
            continue;
          }
          int interDir = 0;
          int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
          Mv chainedMv[NUM_REF_PIC_LIST_01];
          chainedMv[REF_PIC_LIST_0].setZero();
          chainedMv[REF_PIC_LIST_1].setZero();

          //deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);

          const Slice* pColSlice = nullptr;
          for (const auto s : pColPic->slices)
          {
            if (s->getIndependentSliceIdx() == miCascaded.sliceIdx)
            {
              pColSlice = s;
              break;
            }
          }
          CHECK(pColSlice == nullptr, "Slice segment not found");

          for (int colList = 0; colList < 2; colList++)
          {
            if (miCascaded.interDir & (1 << colList))
            {
              const int* refRefIdxList = slice.getChainedRefIdx(RefPicList(list), mvField.refIdx, RefPicList(colList), miCascaded.refIdx[colList]);
              int curList = -1;
              int8_t curRefIdx = -1;
              if (miCascaded.isIBCmot)
              {
                if (chainedRefIdx[list] < 0)
                {
                  curList = list;
                  curRefIdx = mvField.refIdx;
                }
                else // BiPredictive IBC
                {
                  int l = 1 - list;
                  curList = l;
                  curRefIdx = refRefIdxList[l];
                }
              }
              else
              {
                for (int l = 0; l < (slice.isInterB() ? 2 : 1) && curRefIdx < 0; l++)
                {
                  if (interDir & (1 << l))
                  {
                    continue;
                  }
                  curList = l;
                  curRefIdx = refRefIdxList[l];
                }
              }
              if (curRefIdx >= 0)
              {
                CHECK(interDir & (1 << curList), "Already use list");
                interDir |= 1 << curList;
                chainedRefIdx[curList] = curRefIdx;
                chainedMv[curList] = mvField.mv + miCascaded.mv[colList];
                if (!slice.isInterB())
                {
                  break;
                }
              }
            }
          }
          if (interDir == 0)
          {
            continue;
          }

#if AMVP_MERGE_MODE
          bool isValidAmMode = checkIsValidMergeMvCand(pu, chainedRefIdx);
          if (isValidAmMode)
          {
#endif
            mrgCtx.interDirNeighbours[cnt] = interDir;
            mrgCtx.mvFieldNeighbours[cnt][0].setMvField(chainedMv[0], chainedRefIdx[0]);
#if GDR_ENABLED
            if (isEncodeGdrClean)
            {
              mrgCtx.mvValid[cnt][0] = cs.isClean(pu.Y().bottomRight(), chainedMv[0], REF_PIC_LIST_0, chainedRefIdx[0]);
            }
#endif
            if (slice.isInterB())
            {
              mrgCtx.mvFieldNeighbours[cnt][1].setMvField(chainedMv[1], chainedRefIdx[1]);
#if MULTI_HYP_PRED
              mrgCtx.addHypNeighbours[cnt].clear();
#endif
#if GDR_ENABLED
              if (isEncodeGdrClean)
              {
                mrgCtx.mvValid[cnt][1] = cs.isClean(pu.Y().bottomRight(), chainedMv[1], REF_PIC_LIST_1, chainedRefIdx[1]);
              }
#endif
            }

#if AMVP_MERGE_MODE
            if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
            {
              mrgCtx.interDirNeighbours[cnt] = pu.amvpMergeModeFlag[0] ? 1 : 2;
              mrgCtx.mvFieldNeighbours[cnt][(pu.amvpMergeModeFlag[0] ? 1 : 0)].setMvField(Mv(), -1);
            }
#endif

            mrgCtx.useAltHpelIf[cnt] = false;
#if INTER_LIC
            mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
            mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;

#if JVET_AA0070_RRIBC
            mrgCtx.rribcFlipTypes[cnt] = 0;
#endif

#if NON_ADJACENT_MRG_CAND || GPM_EXTENSION
            if (!mrgCtx.xCheckSimilarMotion(cnt, mvdSimilarityThresh))
#endif
            {
              if (mrgCandIdx == cnt)
              {
                return;
              }
              cnt++;
              if (cnt == maxNumMergeCand)
              {
                break;
              }
            }
#if INTER_LIC
            else
            {
              mrgCtx.initMrgCand(cnt);
            }
#endif
#if AMVP_MERGE_MODE
          }
#endif
        }
      }
    }
  }
#endif

#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
  int32_t arrayAddr = cnt;
#else
  uint32_t arrayAddr = cnt;
#endif
#if SKIP_ZERO_PAD_CAND
  mrgCtx.numCandToTestEnc = cnt;
#endif
  int numRefIdx = slice.isInterB() ? std::min(slice.getNumRefIdx(REF_PIC_LIST_0), slice.getNumRefIdx(REF_PIC_LIST_1))
                                   : slice.getNumRefIdx(REF_PIC_LIST_0);
#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
  {
    int mergeRefIdx = 0;
    const int targetMaxNumMergeCand = mrgCtx.numValidMergeCand;
    mrgCtx.numValidMergeCand = arrayAddr;
    while ((mrgCtx.numValidMergeCand < targetMaxNumMergeCand) && (mergeRefIdx < numRefIdx))
    {
      if (pu.cu->slice->getAmvpMergeModeValidCandPair(pu.amvpMergeModeFlag[0] ? mergeRefIdx : pu.refIdx[0],
        pu.amvpMergeModeFlag[0] ? pu.refIdx[1] : mergeRefIdx) == false)
      {
        mergeRefIdx++;
        continue;
      }
      mrgCtx.interDirNeighbours[mrgCtx.numValidMergeCand] = amvpMergeCtxMergeDir;
      mrgCtx.bcwIdx[mrgCtx.numValidMergeCand] = BCW_DEFAULT;
#if INTER_LIC
      mrgCtx.licFlags[mrgCtx.numValidMergeCand] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.setDefaultLICParamToCtx(mrgCtx.numValidMergeCand);
#endif
#endif
      mrgCtx.useAltHpelIf[mrgCtx.numValidMergeCand] = false;
      mrgCtx.mvFieldNeighbours[mrgCtx.numValidMergeCand][1 - amvpRefList].setMvField(Mv(0, 0), mergeRefIdx);
      mrgCtx.mvFieldNeighbours[mrgCtx.numValidMergeCand][amvpRefList].setMvField(Mv(0, 0), -1);
      mrgCtx.numValidMergeCand++;
      mergeRefIdx++;
    }
    return;
  }
#endif

  int r = 0;
  int refcnt = 0;
  while (arrayAddr < maxNumMergeCand)
  {
    mrgCtx.interDirNeighbours[arrayAddr] = 1;
    mrgCtx.bcwIdx[arrayAddr]             = BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags[arrayAddr] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(arrayAddr);
#endif
#endif
    mrgCtx.mvFieldNeighbours[arrayAddr][0].setMvField(Mv(0, 0), r);
    mrgCtx.useAltHpelIf[arrayAddr] = false;
#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[arrayAddr].clear();
#endif
#if GDR_ENABLED
    // GDR: zero mv(0,0)
    if (isEncodeGdrClean)
    {
      mrgCtx.mvPos[arrayAddr][0]   = Position(0, 0);
      mrgCtx.mvSolid[arrayAddr][0] = allCandSolidInAbove;
      mrgCtx.mvValid[arrayAddr][0] = cs.isClean(pu.Y().bottomRight(), Mv(0, 0), REF_PIC_LIST_0, r);
    }
#endif
    if (slice.isInterB())
    {
      mrgCtx.interDirNeighbours[arrayAddr] = 3;
      mrgCtx.mvFieldNeighbours[arrayAddr][1].setMvField(Mv(0, 0), r);
#if GDR_ENABLED
      // GDR: zero mv(0,0)
      if (isEncodeGdrClean)
      {
        mrgCtx.mvPos[arrayAddr][1]   = Position(0, 0);
        mrgCtx.mvSolid[arrayAddr][1] = allCandSolidInAbove;
        mrgCtx.mvValid[arrayAddr][1] = cs.isClean(pu.Y().bottomRight(), Mv(0, 0), (RefPicList) REF_PIC_LIST_1, r);
      }
#endif
    }

    arrayAddr++;

    if (refcnt == numRefIdx - 1)
    {
      r = 0;
    }
    else
    {
      ++r;
      ++refcnt;
    }
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
    if (arrayAddr < maxNumMergeCand && arrayAddr == cnt + 1)
    {
      if (addMergeHMVPCandFromAffModel(pu, mrgCtx, mrgCandIdx, arrayAddr
#if GPM_EXTENSION
                                       ,
                                       mvdSimilarityThresh
#endif
                                       ))
      {
        return;
      }
    }
#endif
  }
  mrgCtx.numValidMergeCand = arrayAddr;
}

#if ADAPT_DMVR || JVET_AG0276_NLIC
bool PU::isBiPredFromDifferentDirEqDistPoc(const PredictionUnit& pu, int refIdx0, int refIdx1)
{
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (CU::isIBC(*pu.cu))
  {
    return false;
  }
#endif
  if (refIdx0 >= 0 && refIdx1 >= 0)
  {
    if (pu.cu->slice->getRefPic(REF_PIC_LIST_0, refIdx0)->longTerm
      || pu.cu->slice->getRefPic(REF_PIC_LIST_1, refIdx1)->longTerm)
    {
      return false;
    }
    const int poc0 = pu.cu->slice->getRefPOC(REF_PIC_LIST_0, refIdx0);
    const int poc1 = pu.cu->slice->getRefPOC(REF_PIC_LIST_1, refIdx1);
    const int poc = pu.cu->slice->getPOC();
    if ((poc - poc0)*(poc - poc1) < 0)
    {
      if (abs(poc - poc0) == abs(poc - poc1))
      {
        return true;
      }
    }
  }
  return false;
}
#endif
#if ADAPT_DMVR
bool PU::isBMMergeFlagCoded(const PredictionUnit& pu)
{
  if (!pu.cs->slice->getCheckLDC()
    && pu.cs->slice->getUseBM()
    )
  {
    return (pu.cs->sps->getMaxNumBMMergeCand() > 0);
  }
  return false;
}

bool PU::addBMMergeHMVPCand(const CodingStructure &cs, MergeCtx &mrgCtx, const int &mrgCandIdx,
  const uint32_t maxNumMergeCandMin1, int &cnt, const bool isAvailableA1,
  const MotionInfo miLeft, const bool isAvailableB1, const MotionInfo miAbove,
  const bool ibcFlag, const bool isGt4x4
#if CMVP
  , MergeCtx& tmpMrgCtx, int& tmpMrgIdx
#endif
, const uint32_t mvdSimilarityThresh
)
{
  const Slice& slice = *cs.slice;
  MotionInfo miNeighbor;

#if IBC_ARMC_TM
  CHECK(ibcFlag, "IBC not compatible with adaptive DMVR");
  auto &lut = cs.motionLut.lut;
#else
  auto &lut = ibcFlag ? cs.motionLut.lutIbc : cs.motionLut.lut;
#endif
  int num_avai_candInLUT = (int)lut.size();

  for (int mrgIdx = 1; mrgIdx <= num_avai_candInLUT; mrgIdx++)
  {
    miNeighbor = lut[num_avai_candInLUT - mrgIdx];

    if (mrgIdx > 2 || ((mrgIdx > 1 || !isGt4x4) && ibcFlag)
      || ((!isAvailableA1 || (miLeft != miNeighbor)) && (!isAvailableB1 || (miAbove != miNeighbor))))
    {
#if INTER_LIC
      mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
      if (ibcFlag)
      {
        CHECK(mrgCtx.licFlags[cnt], "addMergeHMVPCand: LIC is not used with IBC mode")
      }
#endif

      bool isBmCand = false;
      int refIdx0 = miNeighbor.refIdx[0];
      int refIdx1 = miNeighbor.refIdx[1];
      if (refIdx0 >= 0 && refIdx1 >= 0
#if !MULTI_PASS_DMVR_EXTENSION
        && miNeighbor.bcwIdx == BCW_DEFAULT
#endif
        )
      {
        if (cs.slice->getRefPic(REF_PIC_LIST_0, refIdx0)->longTerm
          || cs.slice->getRefPic(REF_PIC_LIST_1, refIdx1)->longTerm)
        {
          isBmCand = false;
        }
        const int poc0 = cs.slice->getRefPOC(REF_PIC_LIST_0, refIdx0);
        const int poc1 = cs.slice->getRefPOC(REF_PIC_LIST_1, refIdx1);
        const int poc = cs.slice->getPOC();
        if ((poc - poc0)*(poc - poc1) < 0)
        {
          if (abs(poc - poc0) == abs(poc - poc1))
          {
            isBmCand = true;
          }
        }
      }
      if (!isBmCand)
      {
#if CMVP
        if (tmpMrgIdx < NUM_MERGE_CANDS)
        {
          tmpMrgCtx.interDirNeighbours[tmpMrgIdx] = miNeighbor.interDir;
#if IBC_ARMC_TM
          tmpMrgCtx.useAltHpelIf[tmpMrgIdx] = miNeighbor.useAltHpelIf;
#else
          tmpMrgCtx.useAltHpelIf[tmpMrgIdx] = !ibcFlag && miNeighbor.useAltHpelIf;
#endif

          tmpMrgCtx.mvFieldNeighbours[tmpMrgIdx][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
#if INTER_LIC
          tmpMrgCtx.licFlags[tmpMrgIdx] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          tmpMrgCtx.setDefaultLICParamToCtx(tmpMrgIdx);
#endif
#if !IBC_ARMC_TM
          if (ibcFlag)
          {
            CHECK(tmpMrgCtx.licFlags[cnt], "addMergeHMVPCand: LIC is not used with IBC mode")
          }
#endif
#endif
          if (slice.isInterB())
          {
            tmpMrgCtx.mvFieldNeighbours[tmpMrgIdx][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
            tmpMrgCtx.bcwIdx[tmpMrgIdx] = (tmpMrgCtx.interDirNeighbours[tmpMrgIdx] == 3) ? miNeighbor.bcwIdx : BCW_DEFAULT;
#endif
          }
#if NON_ADJACENT_MRG_CAND
          if (tmpMrgCtx.xCheckSimilarMotion(tmpMrgIdx))
          {
#if INTER_LIC
            tmpMrgCtx.initMrgCand(tmpMrgIdx);
#endif
            continue;
          }
#endif
          tmpMrgIdx++;
        }
#endif
        continue;
      }
      mrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
      mrgCtx.useAltHpelIf[cnt] = !ibcFlag && miNeighbor.useAltHpelIf;

      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
      if (slice.isInterB())
      {
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? miNeighbor.bcwIdx : BCW_DEFAULT;
#endif
      }
#if NON_ADJACENT_MRG_CAND
      if (mrgCtx.xCheckSimilarMotion(cnt))
      {
#if INTER_LIC
        mrgCtx.initMrgCand(cnt);
#endif
        continue;
      }
#endif
      if (mrgCandIdx == cnt)
      {
        return true;
      }
      cnt++;

      if (cnt == maxNumMergeCandMin1)
      {
        break;
      }
    }
  }

  if (cnt < maxNumMergeCandMin1)
  {
    mrgCtx.useAltHpelIf[cnt] = false;
  }
  return false;
}

#if CMVP
void PU::getBMCMVPMergeCandidates(const PredictionUnit &pu, MergeCtx& mergeCtx, MergeCtx& tmpMrgCtx, int maxNumMergeCand, int& cnt)
{
  int mvThreshod = 1;
  for (int i = 0; i < tmpMrgCtx.numValidMergeCand; i++)
  {
    MvField orgMvField[2] = { tmpMrgCtx.mvFieldNeighbours[i][0], tmpMrgCtx.mvFieldNeighbours[i][1] };

    Mv candMv[40];
    int candRefPoc[40];

    const int nrPosCand = 5;
    Position posCand[nrPosCand] = { pu.Y().center(), pu.Y().topLeft(), pu.Y().bottomRight(), pu.Y().topRight(), pu.Y().bottomLeft() };

    for (int posIdx = 0; posIdx < nrPosCand; posIdx++)
    {
      int candCnt = 0;
      if (orgMvField[0].refIdx >= 0)
      {
        candMv[candCnt] = orgMvField[0].mv;
        candRefPoc[candCnt] = pu.cs->slice->getRefPic(REF_PIC_LIST_0, orgMvField[0].refIdx)->getPOC();
        candCnt++;
      }
      if (orgMvField[1].refIdx >= 0)
      {
        candMv[candCnt] = orgMvField[1].mv;
        candRefPoc[candCnt] = pu.cs->slice->getRefPic(REF_PIC_LIST_1, orgMvField[1].refIdx)->getPOC();
        candCnt++;
      }

      for (int traceDir = 0; traceDir < 2; traceDir++)
      {
        if (orgMvField[traceDir].refIdx < 0)
        {
          continue;
        }

        Position tmpPos;
        Mv intTargetListOrgMv = orgMvField[traceDir].mv;
        intTargetListOrgMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        tmpPos = posCand[posIdx].offset(intTargetListOrgMv.hor, intTargetListOrgMv.ver);

        const Picture* targetRefPic = pu.cs->slice->getRefPic(RefPicList(traceDir), orgMvField[traceDir].refIdx);

        if (targetRefPic->isRefScaled(pu.cs->sps, pu.cs->pps))
        {
          continue;
        }

        if (tmpPos.x < 0 || tmpPos.x >= targetRefPic->unscaledPic->getPicWidthInLumaSamples() ||
            tmpPos.y < 0 || tmpPos.y >= targetRefPic->unscaledPic->getPicHeightInLumaSamples())
        {
          continue;
        }
        MotionInfo tmpMotionInfo = targetRefPic->cs->getMotionInfo(tmpPos);

        if (tmpMotionInfo.isInter == false || tmpMotionInfo.isIBCmot == true)
        {
          continue;
        }

        const Mv targetMv = orgMvField[traceDir].mv;
        for (int targetDir = 0; targetDir < 2; targetDir++)
        {
          if (tmpMotionInfo.refIdx[targetDir] < 0)
          {
            continue;
          }

          int chainedRefPoc = targetRefPic->cs->slice->getRefPOC(RefPicList(targetDir), tmpMotionInfo.refIdx[targetDir]);
          const Mv targetChainedMv = targetMv + tmpMotionInfo.mv[targetDir];

          bool redundant = false;
          for (int c = 0; c < candCnt; c++)
          {
            if (candMv[c].hor == targetChainedMv.hor && candMv[c].ver == targetChainedMv.ver && candRefPoc[c] == chainedRefPoc)
            {
              redundant = true;
              break;
            }
          }
          if (!redundant)
          {
            candMv[candCnt] = targetChainedMv;
            candRefPoc[candCnt] = chainedRefPoc;
            candCnt++;
          }
        }
      }

      int bfound = 0;
      for (int cand0 = 0; cand0 < candCnt; cand0++)
      {
        for (int cand1 = 0; cand1 < candCnt; cand1++)
        {
          if (cand0 == cand1)
          {
            continue;
          }

          int refIdxL0 = -1;
          int refIdxL1 = -1;
          for (int tmpRefIdxL0 = 0; tmpRefIdxL0 < pu.cs->slice->getNumRefIdx(REF_PIC_LIST_0); tmpRefIdxL0++)
          {
            if (pu.cs->slice->getRefPOC(REF_PIC_LIST_0, tmpRefIdxL0) == candRefPoc[cand0])
            {
              refIdxL0 = tmpRefIdxL0;
              break;
            }
          }
          for (int tmpRefIdxL1 = 0; tmpRefIdxL1 < pu.cs->slice->getNumRefIdx(REF_PIC_LIST_1); tmpRefIdxL1++)
          {
            if (pu.cs->slice->getRefPOC(REF_PIC_LIST_1, tmpRefIdxL1) == candRefPoc[cand1])
            {
              refIdxL1 = tmpRefIdxL1;
              break;
            }
          }

          if (refIdxL0 < 0 || refIdxL1 < 0)
          {
            continue;
          }

          if (isBiPredFromDifferentDirEqDistPoc(pu, refIdxL0, refIdxL1))
          {
            mergeCtx.interDirNeighbours[cnt] = 3;
            mergeCtx.useAltHpelIf[cnt] = tmpMrgCtx.useAltHpelIf[i];
            mergeCtx.mvFieldNeighbours[cnt][0].mv = candMv[cand0];
            mergeCtx.mvFieldNeighbours[cnt][0].refIdx = refIdxL0;
            mergeCtx.mvFieldNeighbours[cnt][1].mv = candMv[cand1];
            mergeCtx.mvFieldNeighbours[cnt][1].refIdx = refIdxL1;
#if MULTI_PASS_DMVR_EXTENSION
            mergeCtx.bcwIdx[cnt] = BCW_DEFAULT;
#endif
#if INTER_LIC
            mergeCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            mergeCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if NON_ADJACENT_MRG_CAND
            if (!mergeCtx.xCheckSimilarMotion(cnt, mvThreshod))
#endif
            {
              cnt++;
              bfound++;
            }
#if INTER_LIC
            else
            {
              mergeCtx.initMrgCand(cnt);
            }
#endif
          }
          if (cnt == maxNumMergeCand)
          {
            return;
          }
          if (bfound >= 1)
          {
            break;
          }
        }
        if (bfound >= 1)
        {
          break;
        }
      }
    }
  }
}
#endif

void PU::getInterBMCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    const PredictionUnit &pu, MergeCtx& mrgCtx, const int& mrgCandIdx)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure &cs = *pu.cs;
  const Slice &slice = *pu.cs->slice;
  const uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumBMMergeCand();

#if CMVP
  for (uint32_t ui = 0; ui < NUM_MERGE_CANDS; ++ui)
#else
  for (uint32_t ui = 0; ui < maxNumMergeCand; ++ui)
#endif
  {
    mrgCtx.bcwIdx[ui] = BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags[ui] = false;
#if JVET_AG0276_NLIC
    mrgCtx.altLMFlag[ui] = false;
    mrgCtx.altLMParaNeighbours[ui].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(ui);
#endif
#endif
    mrgCtx.interDirNeighbours[ui] = 0;
    mrgCtx.mvFieldNeighbours[ui][0].refIdx = NOT_VALID;
    mrgCtx.mvFieldNeighbours[ui][1].refIdx = NOT_VALID;
    mrgCtx.useAltHpelIf[ui] = false;
#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[ui].clear();
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    mrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1)] = REF_PIC_LIST_X;
    mrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1) + 1] = REF_PIC_LIST_X;
#endif
  }
#if CMVP
  MergeCtx tmpMrgCtx; // store the MI which doesn't match BDMVR condition
  int tmpMrgCtxcnt = 0;
  for (uint32_t ui = 0; ui < NUM_MERGE_CANDS; ++ui)
  {
    tmpMrgCtx.bcwIdx[ui] = BCW_DEFAULT;
#if INTER_LIC
    tmpMrgCtx.licFlags[ui] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    tmpMrgCtx.setDefaultLICParamToCtx(ui);
#endif
#endif
    tmpMrgCtx.interDirNeighbours[ui] = 0;
    tmpMrgCtx.mvFieldNeighbours[ui][0].refIdx = NOT_VALID;
    tmpMrgCtx.mvFieldNeighbours[ui][1].refIdx = NOT_VALID;
    tmpMrgCtx.useAltHpelIf[ui] = false;
#if MULTI_HYP_PRED
    tmpMrgCtx.addHypNeighbours[ui].clear();
#endif
    tmpMrgCtx.candtype[ui] = -1;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    tmpMrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1)] = REF_PIC_LIST_X;
    tmpMrgCtx.refineTmvpParams.refineTmvpRefList[(ui << 1) + 1] = REF_PIC_LIST_X;
#endif
  }
#endif

  mrgCtx.numValidMergeCand = maxNumMergeCand;
  mrgCtx.numCandToTestEnc = maxNumMergeCand;
  // compute the location of the current PU

  int mvThreshod = 1;

  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();
  MotionInfo miAbove, miLeft, miAboveLeft, miAboveRight, miBelowLeft;

  // above
  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);

  bool isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && pu.cu != puAbove->cu && CU::isInter(*puAbove->cu);

  if (isAvailableB1)
  {
    miAbove = puAbove->getMotionInfo(posRT.offset(0, -1));
    if (isBiPredFromDifferentDirEqDistPoc(pu, miAbove.refIdx[0], miAbove.refIdx[1])
      )
    {
      mrgCtx.interDirNeighbours[cnt] = miAbove.interDir;
      mrgCtx.useAltHpelIf[cnt] = miAbove.useAltHpelIf;
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAbove.mv[0], miAbove.refIdx[0]);
      mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAbove.mv[1], miAbove.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
      mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
      if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
      {
#endif
        if (mrgCandIdx == cnt)
        {
          mrgCtx.numValidMergeCand = cnt + 1;
          return;
        }
        cnt++;
#if NON_ADJACENT_MRG_CAND
      }
#if INTER_LIC
      else
      {
        mrgCtx.initMrgCand(cnt);
      }
#endif
#endif
    }
#if CMVP
    else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
    {
      tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miAbove.interDir;
      tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miAbove.useAltHpelIf;
      tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miAbove.mv[0], miAbove.refIdx[0]);
      tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miAbove.mv[1], miAbove.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
      tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
      if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
      {
#endif
        tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
      }
#if INTER_LIC
      else
      {
        tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
      }
#endif
#endif
    }
#endif
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

  //left
  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);

  const bool isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && pu.cu != puLeft->cu && CU::isInter(*puLeft->cu);

  if (isAvailableA1)
  {
    miLeft = puLeft->getMotionInfo(posLB.offset(-1, 0));
    if (!isAvailableB1 || (miAbove != miLeft))
    {
      if (isBiPredFromDifferentDirEqDistPoc(pu, miLeft.refIdx[0], miLeft.refIdx[1])
        )
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miLeft.interDir;
        mrgCtx.useAltHpelIf[cnt] = miLeft.useAltHpelIf;
        // get Mv from Left
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
            return;
          }

          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
#if CMVP
      else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
      {
        tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miLeft.interDir;
        tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miLeft.useAltHpelIf;
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
        if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
        {
#endif
          tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
        }
#endif
#endif
      }
#endif
    }
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

  // above right
  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);

  bool isAvailableB0 = puAboveRight && isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter(*puAboveRight->cu);

  if (isAvailableB0)
  {
    miAboveRight = puAboveRight->getMotionInfo(posRT.offset(1, -1));
    if (!isAvailableB1 || (miAbove != miAboveRight))
    {
      if (isBiPredFromDifferentDirEqDistPoc(pu, miAboveRight.refIdx[0], miAboveRight.refIdx[1])
        )
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miAboveRight.interDir;
        mrgCtx.useAltHpelIf[cnt] = miAboveRight.useAltHpelIf;
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveRight.mv[1], miAboveRight.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
#endif

#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
            return;
          }
          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
#if CMVP
      else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
      {
        tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miAboveRight.interDir;
        tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miAboveRight.useAltHpelIf;
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miAboveRight.mv[1], miAboveRight.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
        if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
        {
#endif
          tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
        }
#endif
#endif
      }
#endif
    }
  }
  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

  //left bottom
  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);

  bool isAvailableA0 = puLeftBottom && isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter(*puLeftBottom->cu);

  if (isAvailableA0)
  {
    miBelowLeft = puLeftBottom->getMotionInfo(posLB.offset(-1, 1));
    if (!isAvailableA1 || (miBelowLeft != miLeft))
    {
      if (isBiPredFromDifferentDirEqDistPoc(pu, miBelowLeft.refIdx[0], miBelowLeft.refIdx[1])
        )
      {
        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miBelowLeft.interDir;
        mrgCtx.useAltHpelIf[cnt] = miBelowLeft.useAltHpelIf;
        // get Mv from Bottom-Left
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miBelowLeft.mv[1], miBelowLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
#endif

#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            return;
          }
          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
#if CMVP
      else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
      {
        tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miBelowLeft.interDir;
        tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miBelowLeft.useAltHpelIf;
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miBelowLeft.mv[1], miBelowLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
        if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
        {
#endif
          tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
        }
#endif
#endif
      }
#endif
    }
  }
  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

  const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);

  bool isAvailableB2 = puAboveLeft && isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel) && CU::isInter(*puAboveLeft->cu);

  if (isAvailableB2)
  {
    miAboveLeft = puAboveLeft->getMotionInfo(posLT.offset(-1, -1));
    if ((!isAvailableA1 || (miLeft != miAboveLeft)) && (!isAvailableB1 || (miAbove != miAboveLeft)))
    {
      if (isBiPredFromDifferentDirEqDistPoc(pu, miAboveLeft.refIdx[0], miAboveLeft.refIdx[1])
        )
      {

        // get Inter Dir
        mrgCtx.interDirNeighbours[cnt] = miAboveLeft.interDir;
        mrgCtx.useAltHpelIf[cnt] = miAboveLeft.useAltHpelIf;
        // get Mv from Above-Left
        mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
        mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveLeft.mv[1], miAboveLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
#endif

#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
            return;
          }

          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
#if CMVP
      else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
      {
        tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miAboveLeft.interDir;
        tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miAboveLeft.useAltHpelIf;
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miAboveLeft.mv[1], miAboveLeft.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
        tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
        if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
        {
#endif
          tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
        }
#endif
#endif
      }
#endif
    }
  }
  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

#if INTER_RM_SIZE_CONSTRAINTS
  if (slice.getPicHeader()->getEnableTMVPFlag())
#else
  if (slice.getPicHeader()->getEnableTMVPFlag() && (pu.lumaSize().width + pu.lumaSize().height > 12))
#endif
  {
    //>> MTK colocated-RightBottom
    // offset the pos to be sure to "point" to the same position the uiAbsPartIdx would've pointed to
    Position posRB = pu.Y().bottomRight().offset(-3, -3);
    const PreCalcValues& pcv = *cs.pcv;

    Position posC0;
    Position posC1 = pu.Y().center();
    bool C0Avail = false;
    bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
    const SubPic& curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
    if (curSubPic.getTreatedAsPicFlag())
    {
      boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
        (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
    }
    if (boundaryCond)
    {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
      int posYInCtu = posRB.y & pcv.maxCUHeightMask;
      if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
      {
        posC0 = posRB.offset(4, 4);
        C0Avail = true;
      }
    }

    Mv        cColMv;
    int       iRefIdx = 0;
    int       dir = 0;
    unsigned  uiArrayAddr = cnt;
    bool      bExistMV = (C0Avail && getColocatedMVP(pu, REF_PIC_LIST_0, posC0, cColMv, iRefIdx, false
#if JVET_Y0134_TMVP_REFPIC
        , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        , &refineTmvpFirstPassParams
#endif
        ))
      || getColocatedMVP(pu, REF_PIC_LIST_0, posC1, cColMv, iRefIdx, false
#if JVET_Y0134_TMVP_REFPIC
          , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          );
    if (bExistMV)
    {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
      {
        int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
        refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
          , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
          &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
          refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
      }
#endif
      dir |= 1;
      mrgCtx.mvFieldNeighbours[uiArrayAddr][0].setMvField(cColMv, iRefIdx);
    }

    if (slice.isInterB())
    {
#if JVET_Y0134_TMVP_REFPIC
      iRefIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
      bExistMV = (C0Avail && getColocatedMVP(pu, REF_PIC_LIST_1, posC0, cColMv, iRefIdx, false
#if JVET_Y0134_TMVP_REFPIC
          , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          ))
        || getColocatedMVP(pu, REF_PIC_LIST_1, posC1, cColMv, iRefIdx, false
#if JVET_Y0134_TMVP_REFPIC
            , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            );
      if (bExistMV)
      {
  #if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif
        dir |= 2;
        mrgCtx.mvFieldNeighbours[uiArrayAddr][1].setMvField(cColMv, iRefIdx);
      }
    }

    if (dir != 0)
    {
      bool addTMvp = isBiPredFromDifferentDirEqDistPoc(pu, mrgCtx.mvFieldNeighbours[uiArrayAddr][0].refIdx, mrgCtx.mvFieldNeighbours[uiArrayAddr][1].refIdx);
      if (addTMvp)
      {
        mrgCtx.interDirNeighbours[uiArrayAddr] = dir;
        mrgCtx.useAltHpelIf[uiArrayAddr] = false;
#if MULTI_PASS_DMVR_EXTENSION
        mrgCtx.bcwIdx[uiArrayAddr] = BCW_DEFAULT;
#endif
#if MULTI_HYP_PRED
        mrgCtx.addHypNeighbours[uiArrayAddr].clear();
#endif
#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
            return;
          }

          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
#if CMVP
      else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
      {
        tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = dir;
        tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = false;
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0] = mrgCtx.mvFieldNeighbours[uiArrayAddr][0];
        tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1] = mrgCtx.mvFieldNeighbours[uiArrayAddr][1];
#if MULTI_PASS_DMVR_EXTENSION
        tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if MULTI_HYP_PRED
        tmpMrgCtx.addHypNeighbours[tmpMrgCtxcnt].clear();
#endif
#if NON_ADJACENT_MRG_CAND
        if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
        {
#endif
          tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
        }
#endif
#endif
      }
#endif
    }
  }

  // early termination
  if (cnt == maxNumMergeCand)
  {
    mrgCtx.numValidMergeCand = cnt;
    return;
  }

  int maxNumMergeCandMin1 = maxNumMergeCand - 1;
#if NON_ADJACENT_MRG_CAND
  MotionInfo miNeighbor;
  int offsetX = 0;
  int offsetY = 0;
  const int iNACANDIDATE_NUM[4] = { 3, 5, 5, 5 };
  const int idxMap[4][5] = { { 0, 1, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 } };

  for (int iDistanceIndex = 0; iDistanceIndex < NADISTANCE_LEVEL && cnt < maxNumMergeCandMin1; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int NASPIdx = 0; NASPIdx < iNACANDIDATE_NUM[iDistanceIndex] && cnt < maxNumMergeCandMin1; NASPIdx++)
    {
      switch (idxMap[iDistanceIndex][NASPIdx])
      {
      case 0:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = pu.Y().width + iNADistanceHor - 1; offsetY = -iNADistanceVer - 1; break;
      case 2:offsetX = pu.Y().width >> 1;   offsetY = -iNADistanceVer - 1;    break;
      case 3:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height >> 1; break;
      case 4:offsetX = -iNADistanceHor - 1; offsetY = -iNADistanceVer - 1;    break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);

      if (isAvailableNonAdjacent)
      {
        miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));


        if (isBiPredFromDifferentDirEqDistPoc(pu, miNeighbor.refIdx[0], miNeighbor.refIdx[1])
          )
        {
          // get Inter Dir
          mrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
          // get Mv from Above-Left
          mrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
          mrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
          mrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
          mrgCtx.bcwIdx[cnt] = (mrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#endif

#if NON_ADJACENT_MRG_CAND
          if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
#endif
          {
            if (mrgCandIdx == cnt)
            {
              mrgCtx.numValidMergeCand = cnt + 1;
              return;
            }
            cnt++;
          }
#if NON_ADJACENT_MRG_CAND
#if INTER_LIC
          else
          {
            mrgCtx.initMrgCand(cnt);
          }
#endif
#endif
        }
#if CMVP
        else if (tmpMrgCtxcnt < NUM_MERGE_CANDS)
        {
          tmpMrgCtx.interDirNeighbours[tmpMrgCtxcnt] = miNeighbor.interDir;
          tmpMrgCtx.useAltHpelIf[tmpMrgCtxcnt] = miNeighbor.useAltHpelIf;
          tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
          tmpMrgCtx.mvFieldNeighbours[tmpMrgCtxcnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
#if MULTI_PASS_DMVR_EXTENSION
          tmpMrgCtx.bcwIdx[tmpMrgCtxcnt] = BCW_DEFAULT;
#endif
#if NON_ADJACENT_MRG_CAND
          if (!tmpMrgCtx.xCheckSimilarMotion(tmpMrgCtxcnt, mvThreshod))
          {
#endif
            tmpMrgCtxcnt++;
#if NON_ADJACENT_MRG_CAND
          }
#if INTER_LIC
          else
          {
            tmpMrgCtx.initMrgCand(tmpMrgCtxcnt);
          }
#endif
#endif
        }
#endif
      }
    }
  }
#endif

  if (cnt < maxNumMergeCandMin1)
  {
    bool isGt4x4 = true;
    bool bFound = addBMMergeHMVPCand(cs, mrgCtx, mrgCandIdx, maxNumMergeCandMin1, cnt
      , isAvailableA1, miLeft, isAvailableB1, miAbove
      , CU::isIBC(*pu.cu)
      , isGt4x4
#if CMVP
      , tmpMrgCtx, tmpMrgCtxcnt
#endif
    );

    if (bFound)
    {
      return;
    }
  }
#if JVET_AI0183_MVP_EXTENSION
  if (cnt < maxNumMergeCandMin1 && pu.cs->slice->getSliceType() == B_SLICE && pu.cs->slice->getCheckLDC() == false
#if TODO_sps_config
      && pu.cs->slice->getSPS()->getConfigScaledMvExtBiTmvp() == true
#endif
      )
  {
    IntersectingMvData intersectingMvData;
    pu.cu->slice->getPuIntersectingMv(pu.lumaPos(), pu.lumaSize(), &intersectingMvData);
    int8_t ictIndex = 0;
    while (cnt < maxNumMergeCandMin1 && ictIndex < intersectingMvData.intersectingNr)
    {
      mrgCtx.initMrgCand(cnt);
      mrgCtx.interDirNeighbours [cnt] = 3;
      mrgCtx.mvFieldNeighbours  [cnt][0].setMvField(intersectingMvData.intersectingMv[ictIndex][0], intersectingMvData.intersectingRefIdx[ictIndex][0]);
      mrgCtx.mvFieldNeighbours  [cnt][1].setMvField(intersectingMvData.intersectingMv[ictIndex][1], intersectingMvData.intersectingRefIdx[ictIndex][1]);
      if (isBiPredFromDifferentDirEqDistPoc(pu, mrgCtx.mvFieldNeighbours[cnt][0].refIdx, mrgCtx.mvFieldNeighbours[cnt][1].refIdx))
      {
        if (mrgCtx.xCheckSimilarMotion(cnt, mvThreshod) == false)
        {
          if (mrgCandIdx == cnt)
          {
            mrgCtx.numValidMergeCand = cnt + 1;
            mrgCtx.numCandToTestEnc = cnt + 1;
            return;
          }
          cnt++;
          if (cnt == maxNumMergeCand)
          {
            mrgCtx.numValidMergeCand = cnt;
            mrgCtx.numCandToTestEnc = cnt;
            return;
          }
        }
      }
      ictIndex++;
    }
  }
#endif

#if CMVP
  if (cnt < maxNumMergeCand)
  {
    tmpMrgCtx.numValidMergeCand = tmpMrgCtxcnt;
    getBMCMVPMergeCandidates(pu, mrgCtx, tmpMrgCtx, maxNumMergeCand, cnt);

    if (cnt == maxNumMergeCand)
    {
      mrgCtx.numValidMergeCand = cnt;
      return;
    }
  }
#endif

  {
    if (cnt > 1 && cnt < maxNumMergeCand)
    {
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(0, 0), NOT_VALID);
      mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(0, 0), NOT_VALID);
#if INTER_LIC
      mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED
      mrgCtx.addHypNeighbours[cnt].clear();
#endif
      mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
      // calculate average MV for L0 and L1 seperately
      unsigned char interDir = 0;
      mrgCtx.useAltHpelIf[cnt] = (mrgCtx.useAltHpelIf[0] == mrgCtx.useAltHpelIf[1]) ? mrgCtx.useAltHpelIf[0] : false;
      for (int refListId = 0; refListId < (slice.isInterB() ? 2 : 1); refListId++)
      {
        const short refIdxI = mrgCtx.mvFieldNeighbours[0][refListId].refIdx;
        const short refIdxJ = mrgCtx.mvFieldNeighbours[1][refListId].refIdx;

        // both MVs are invalid, skip
        if (refIdxI != refIdxJ)
        {
          continue;
        }

        interDir += 1 << refListId;
        const Mv& MvI = mrgCtx.mvFieldNeighbours[0][refListId].mv;
        const Mv& MvJ = mrgCtx.mvFieldNeighbours[1][refListId].mv;

        // average two MVs
        Mv avgMv = MvI;
        avgMv += MvJ;
        avgMv >>= 1;

        mrgCtx.mvFieldNeighbours[cnt][refListId].setMvField(avgMv, refIdxI);
      }

      mrgCtx.interDirNeighbours[cnt] = interDir;
      if (interDir == 3 && isBiPredFromDifferentDirEqDistPoc(pu, mrgCtx.mvFieldNeighbours[cnt][0].refIdx, mrgCtx.mvFieldNeighbours[cnt][1].refIdx))
      {
#if NON_ADJACENT_MRG_CAND
        if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
        {
#endif
          cnt++;
#if NON_ADJACENT_MRG_CAND
        }
#if INTER_LIC
        else
        {
          mrgCtx.initMrgCand(cnt);
        }
#endif
#endif
      }
    }

    // early termination
    if (cnt == maxNumMergeCand)
    {
      mrgCtx.numValidMergeCand = cnt;
      return;
    }
  }

  mrgCtx.numCandToTestEnc = cnt;

  if (cnt < maxNumMergeCand)
  {
    mrgCtx.interDirNeighbours[cnt] = 3;
    mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED
    mrgCtx.addHypNeighbours[cnt].clear();
#endif
    mrgCtx.useAltHpelIf[cnt] = false;
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(0, 0), pu.cs->slice->getBMDefaultRefIdx(0));
    mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(0, 0), pu.cs->slice->getBMDefaultRefIdx(1));
#if NON_ADJACENT_MRG_CAND
    if (!mrgCtx.xCheckSimilarMotion(cnt, mvThreshod))
#endif
    {
      if (mrgCandIdx == cnt)
      {
        mrgCtx.numValidMergeCand = cnt + 1;
        return;
      }
      cnt++;
    }
  }
  mrgCtx.numValidMergeCand = cnt;
}
#endif
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
uint32_t PU::getAltMergeMvdThreshold(const PredictionUnit &pu)
{
  uint32_t numPixels = pu.lwidth() * pu.lheight();
  if (numPixels < 64)
  {
    return 1 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else if (numPixels < 256)
  {
    return 2 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else
  {
    return 4 << MV_FRACTIONAL_BITS_INTERNAL;
  }
}

#if INTER_LIC
bool PU::isValidAltMergeCandidate(const PredictionUnit &pu, bool isBRCand
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  , bool isLicInheritCand
#endif
)
#else
bool PU::isValidAltMergeCandidate(const PredictionUnit &pu
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  , bool isLicInheritCand
#endif
)
#endif
{
#if INTER_LIC && JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  CHECK(isBRCand && isLicInheritCand, "Impossible comfiguration");
#endif
  bool valid = true;
  if (!CU::isInter(*pu.cu))
  {
    valid = false;
  }
  if (pu.cu->geoFlag)
  {
    valid = false;
}
  if (pu.mergeFlag && pu.mergeType == MergeType::SUBPU_ATMVP)
  {
    valid = false;
  }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (isLicInheritCand)
  {
    valid &= pu.cu->licFlag;
  }
#endif
  if (!valid)
  {
    return false;
  }

#if INTER_LIC
  bool trivial = false;
  if (!isBRCand)
  {
    trivial = (pu.cu->altLMParaUnit.scale[0] == 32 && pu.cu->altLMParaUnit.offset[0] == 0);
  }
  else
  {
    trivial = (pu.cu->altLMBRParaUnit.scale[0] == 32 && pu.cu->altLMBRParaUnit.offset[0] == 0);
  }
#else
  bool trivial = (pu.cu->altLMParaUnit.scale[0] == 32 && pu.cu->altLMParaUnit.offset[0] == 0);
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (isLicInheritCand)
  {
    trivial = (!(pu.interDir & 0x01) || (pu.cu->licScale[0][0] == 32 && pu.cu->licOffset[0][0] == 0))
      && (!(pu.interDir & 0x02) || (pu.cu->licScale[1][0] == 32 && pu.cu->licOffset[1][0] == 0));
  }
#endif
  if (trivial)
  {
    return false;
  }
  return true;
}

void PU::getAltMergeCandidates(const PredictionUnit &pu, AltLMMergeCtx& cMrgCtx
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  , bool isLicInheritCand
#endif
)
{
  const uint32_t         maxNumMergeCand = 
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    isLicInheritCand ? LIC_INHERIT_ALT_MRG_MAX_NUM_CANDS :
#endif
                       ALT_MRG_MAX_NUM_CANDS;
  const unsigned         plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure& cs = *pu.cs;
  const Slice&           slice = *pu.cs->slice;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool allowAltModel = true;
#endif
  const uint32_t         mvdSimilarityThresh = getAltMergeMvdThreshold(pu);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  cMrgCtx.numValidMergeCand = 0;
#endif
  for (int i = 0; i < maxNumMergeCand; i++)
  {
    cMrgCtx.initAltLMMergeCtx(i);
  }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  auto setLicModelAndMotionSimilarityCheck = [&](int& cnt, const PredictionUnit* puNei)
  {
    bool isValid = (isLicInheritCand && puNei->cu->licFlag && !puNei->cu->altLMFlag);
    isValid |= !isLicInheritCand;
    if (isValid)
    {
      if (isLicInheritCand)
      {
        cMrgCtx.licFlags[cnt] = true;
        cMrgCtx.loadLICParamFromPu(puNei, cnt, allowAltModel, true);
#if JVET_AG0276_NLIC
        cMrgCtx.altLMParaNeighbours[cnt].resetAltLinearModel();
#endif
        cMrgCtx.setInheritAndLICFlags(cnt);
        isValid = cMrgCtx.licInheritPara[cnt];
      }
      else
      {
#if JVET_AG0276_NLIC
        cMrgCtx.licFlags[cnt] = false;
        cMrgCtx.setDefaultLICParamToCtx(cnt);
        cMrgCtx.altLMParaNeighbours[cnt] = puNei->cu->altLMParaUnit;
#else
        CHECK(true, "Unsupported mode");
#endif
      }
    }

    if (isValid && !cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
      cMrgCtx.numValidMergeCand = cnt;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  };
#endif
  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();

  // above
  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);
  bool                 isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && CU::isInter(*puAbove->cu);
  if (isAvailableB1 && PU::isValidAltMergeCandidate(*puAbove
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
    , false
#endif
    , isLicInheritCand
#endif
    ))
  {
    MotionInfo miAbove = puAbove->getMotionInfo(posRT.offset(0, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAbove.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAbove.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAbove.mv[0], miAbove.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAbove.mv[1], miAbove.refIdx[1]);
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setLicModelAndMotionSimilarityCheck(cnt, puAbove);
#else
    cMrgCtx.altLMParaNeighbours[cnt] = puAbove->cu->altLMParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
#endif
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  //left
  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);
  const bool            isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && CU::isInter(*puLeft->cu);
  if (isAvailableA1 && PU::isValidAltMergeCandidate(*puLeft
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
    , false
#endif
    , isLicInheritCand
#endif
    ))
  {
    MotionInfo miLeft = puLeft->getMotionInfo(posLB.offset(-1, 0));
    cMrgCtx.interDirNeighbours[cnt] = miLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setLicModelAndMotionSimilarityCheck(cnt, puLeft);
#else
    cMrgCtx.altLMParaNeighbours[cnt] = puLeft->cu->altLMParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
#endif
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  // above right
  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);
  const bool            isAvailableB0 = puAboveRight && isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter(*puAboveRight->cu);
  if (isAvailableB0 && PU::isValidAltMergeCandidate(*puAboveRight
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
    , false
#endif
    , isLicInheritCand
#endif
    ))
  {
    MotionInfo miAboveRight = puAboveRight->getMotionInfo(posRT.offset(1, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAboveRight.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAboveRight.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveRight.mv[1], miAboveRight.refIdx[1]);
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setLicModelAndMotionSimilarityCheck(cnt, puAboveRight);
#else
    cMrgCtx.altLMParaNeighbours[cnt] = puAboveRight->cu->altLMParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
#endif
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  //left bottom
  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);
  bool                 isAvailableA0 = puLeftBottom && isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter(*puLeftBottom->cu);
  if (isAvailableA0 && PU::isValidAltMergeCandidate(*puLeftBottom
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
    , false
#endif
    , isLicInheritCand
#endif
    ))
  {
    MotionInfo miBelowLeft = puLeftBottom->getMotionInfo(posLB.offset(-1, 1));
    cMrgCtx.interDirNeighbours[cnt] = miBelowLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miBelowLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miBelowLeft.mv[1], miBelowLeft.refIdx[1]);
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setLicModelAndMotionSimilarityCheck(cnt, puLeftBottom);
#else
    cMrgCtx.altLMParaNeighbours[cnt] = puLeftBottom->cu->altLMParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
#endif
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  // above left
  const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);
  bool                 isAvailableB2 = puAboveLeft && isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel) && CU::isInter(*puAboveLeft->cu);
  if (isAvailableB2 && PU::isValidAltMergeCandidate(*puAboveLeft
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
    , false
#endif
    , isLicInheritCand
#endif
    ))
  {
    MotionInfo miAboveLeft = puAboveLeft->getMotionInfo(posLT.offset(-1, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAboveLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAboveLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveLeft.mv[1], miAboveLeft.refIdx[1]);
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setLicModelAndMotionSimilarityCheck(cnt, puAboveLeft);
#else
    cMrgCtx.altLMParaNeighbours[cnt] = puAboveLeft->cu->altLMParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
#endif
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  int offsetX = 0;
  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.Y().width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.Y().height >> 1;

  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] = { { 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;               offsetY = offsetY0 = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = offsetX1 = pu.Y().width + iNADistanceHor - 1; offsetY = offsetY1 = -iNADistanceVer - 1;                break;
      case 2:offsetX = offsetX2;                                     offsetY = offsetY1;                                      break;
      case 3:offsetX = offsetX0;                                     offsetY = offsetY2;                                      break;
      case 4:offsetX = offsetX0;                                     offsetY = offsetY1;                                      break;
      case 5:offsetX = -1;                                           offsetY = offsetY0;                                      break;
      case 6:offsetX = offsetX1;                                     offsetY = -1;                                            break;
      case 7:offsetX = offsetX0 >> 1;                                offsetY = offsetY0;                                      break;
      case 8:offsetX = offsetX1;                                     offsetY = offsetY1 >> 1;                                 break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && PU::isValidAltMergeCandidate(*puNonAdjacent
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
        , false
#endif
        , isLicInheritCand
#endif
        ))
      {
        MotionInfo miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));
        cMrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
        cMrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
        cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
        cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
        if (slice.isInterB())
        {
          cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
        }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        setLicModelAndMotionSimilarityCheck(cnt, puNonAdjacent);
#else
        cMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMParaUnit;
        if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
        {
          cnt++;
        }
        else
        {
          cMrgCtx.initAltLMMergeCtx(cnt);
        }
#endif
      }
    }
  }

  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5] = { { 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate2[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap2[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;                                                         offsetY = offsetY2 + ((pu.Y().height + iNADistanceVer - 1 - offsetY2) >> 1); break;
      case 1:offsetX = offsetX2 + ((pu.Y().width + iNADistanceHor - 1 - offsetX2) >> 1);                       offsetY = offsetY0 = -iNADistanceVer - 1; break;
      case 2:offsetX = offsetX0;                                                                               offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3:offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1);                                                offsetY = offsetY0; break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && PU::isValidAltMergeCandidate(*puNonAdjacent
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
        , false
#endif
        , isLicInheritCand
#endif
        ))
      {
        MotionInfo miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));
        cMrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
        cMrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
        cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
        cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
        if (slice.isInterB())
        {
          cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
        }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        setLicModelAndMotionSimilarityCheck(cnt, puNonAdjacent);
#else
        cMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMParaUnit;
        if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
        {
          cnt++;
        }
        else
        {
          cMrgCtx.initAltLMMergeCtx(cnt);
        }
#endif
      }
    }
  }

  cMrgCtx.numValidMergeCand = cnt;
  return;
}
#if INTER_LIC
void PU::getAltBRMergeCandidates(const PredictionUnit &pu, AltLMMergeCtx& cMrgCtx)
{
  const uint32_t         maxNumMergeCand = ALT_MRG_MAX_NUM_CANDS;
  const unsigned         plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure& cs = *pu.cs;
  const Slice&           slice = *pu.cs->slice;
  const uint32_t         mvdSimilarityThresh = getAltMergeMvdThreshold(pu);

  for (int i = 0; i < maxNumMergeCand; i++)
  {
    cMrgCtx.initAltLMMergeCtx(i);
  }

  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();

  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);
  bool                 isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && CU::isInter(*puAbove->cu);
  if (isAvailableB1 && PU::isValidAltMergeCandidate(*puAbove, true))
  {
    MotionInfo miAbove = puAbove->getMotionInfo(posRT.offset(0, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAbove.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAbove.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAbove.mv[0], miAbove.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAbove.mv[1], miAbove.refIdx[1]);
    }
    cMrgCtx.altLMParaNeighbours[cnt] = puAbove->cu->altLMBRParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);
  const bool            isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && CU::isInter(*puLeft->cu);
  if (isAvailableA1 && PU::isValidAltMergeCandidate(*puLeft, true))
  {
    MotionInfo miLeft = puLeft->getMotionInfo(posLB.offset(-1, 0));
    cMrgCtx.interDirNeighbours[cnt] = miLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
    }
    cMrgCtx.altLMParaNeighbours[cnt] = puLeft->cu->altLMBRParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);
  const bool            isAvailableB0 = puAboveRight && isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter(*puAboveRight->cu);
  if (isAvailableB0 && PU::isValidAltMergeCandidate(*puAboveRight, true))
  {
    MotionInfo miAboveRight = puAboveRight->getMotionInfo(posRT.offset(1, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAboveRight.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAboveRight.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveRight.mv[0], miAboveRight.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveRight.mv[1], miAboveRight.refIdx[1]);
    }
    cMrgCtx.altLMParaNeighbours[cnt] = puAboveRight->cu->altLMBRParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);
  bool                 isAvailableA0 = puLeftBottom && isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter(*puLeftBottom->cu);
  if (isAvailableA0 && PU::isValidAltMergeCandidate(*puLeftBottom, true))
  {
    MotionInfo miBelowLeft = puLeftBottom->getMotionInfo(posLB.offset(-1, 1));
    cMrgCtx.interDirNeighbours[cnt] = miBelowLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miBelowLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miBelowLeft.mv[0], miBelowLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miBelowLeft.mv[1], miBelowLeft.refIdx[1]);
    }
    cMrgCtx.altLMParaNeighbours[cnt] = puLeftBottom->cu->altLMBRParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);
  bool                 isAvailableB2 = puAboveLeft && isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel) && CU::isInter(*puAboveLeft->cu);
  if (isAvailableB2 && PU::isValidAltMergeCandidate(*puAboveLeft, true))
  {
    MotionInfo miAboveLeft = puAboveLeft->getMotionInfo(posLT.offset(-1, -1));
    cMrgCtx.interDirNeighbours[cnt] = miAboveLeft.interDir;
    cMrgCtx.useAltHpelIf[cnt] = miAboveLeft.useAltHpelIf;
    cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
    cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miAboveLeft.mv[0], miAboveLeft.refIdx[0]);
    if (slice.isInterB())
    {
      cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miAboveLeft.mv[1], miAboveLeft.refIdx[1]);
    }
    cMrgCtx.altLMParaNeighbours[cnt] = puAboveLeft->cu->altLMBRParaUnit;
    if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
    {
      cnt++;
    }
    else
    {
      cMrgCtx.initAltLMMergeCtx(cnt);
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  int offsetX = 0;
  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.Y().width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.Y().height >> 1;

  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] = { { 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;               offsetY = offsetY0 = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = offsetX1 = pu.Y().width + iNADistanceHor - 1; offsetY = offsetY1 = -iNADistanceVer - 1;                break;
      case 2:offsetX = offsetX2;                                     offsetY = offsetY1;                                      break;
      case 3:offsetX = offsetX0;                                     offsetY = offsetY2;                                      break;
      case 4:offsetX = offsetX0;                                     offsetY = offsetY1;                                      break;
      case 5:offsetX = -1;                                           offsetY = offsetY0;                                      break;
      case 6:offsetX = offsetX1;                                     offsetY = -1;                                            break;
      case 7:offsetX = offsetX0 >> 1;                                offsetY = offsetY0;                                      break;
      case 8:offsetX = offsetX1;                                     offsetY = offsetY1 >> 1;                                 break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && PU::isValidAltMergeCandidate(*puNonAdjacent, true))
      {
        MotionInfo miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));
        cMrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
        cMrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
        cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
        cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
        if (slice.isInterB())
        {
          cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
        }
        cMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMBRParaUnit;
        if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
        {
          cnt++;
        }
        else
        {
          cMrgCtx.initAltLMMergeCtx(cnt);
        }
      }
    }
  }

  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5] = { { 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate2[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap2[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;                                                         offsetY = offsetY2 + ((pu.Y().height + iNADistanceVer - 1 - offsetY2) >> 1); break;
      case 1:offsetX = offsetX2 + ((pu.Y().width + iNADistanceHor - 1 - offsetX2) >> 1);                       offsetY = offsetY0 = -iNADistanceVer - 1; break;
      case 2:offsetX = offsetX0;                                                                               offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3:offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1);                                                offsetY = offsetY0; break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && PU::isValidAltMergeCandidate(*puNonAdjacent, true))
      {
        MotionInfo miNeighbor = puNonAdjacent->getMotionInfo(posLT.offset(offsetX, offsetY));
        cMrgCtx.interDirNeighbours[cnt] = miNeighbor.interDir;
        cMrgCtx.useAltHpelIf[cnt] = miNeighbor.useAltHpelIf;
        cMrgCtx.bcwIdx[cnt] = (cMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
        cMrgCtx.mvFieldNeighbours[cnt][0].setMvField(miNeighbor.mv[0], miNeighbor.refIdx[0]);
        if (slice.isInterB())
        {
          cMrgCtx.mvFieldNeighbours[cnt][1].setMvField(miNeighbor.mv[1], miNeighbor.refIdx[1]);
        }
        cMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMBRParaUnit;
        if (!cMrgCtx.xCheckSameMotion(cnt, mvdSimilarityThresh))
        {
          cnt++;
        }
        else
        {
          cMrgCtx.initAltLMMergeCtx(cnt);
        }
      }
    }
  }

  cMrgCtx.numValidMergeCand = cnt;
  return;
}
#endif
void PU::getAltLMAffineMergeCand(const PredictionUnit &pu, AltLMAffineMergeCtx& affMrgCtx)
{
  const uint32_t         maxNumMergeCand = ALT_AFF_MRG_MAX_NUM_CANDS;
  const unsigned         plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure& cs = *pu.cs;
  const Slice&           slice = *pu.cs->slice;

  for (int i = 0; i < maxNumMergeCand; i++)
  {
    affMrgCtx.initAltLMAffMergeCtx(i);
  }

  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();

  // above
  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);
  bool isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && CU::isInter(*puAbove->cu);
  if (isAvailableB1 && puAbove->cu->affine && (puAbove->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAbove))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAbove->cu->affineType;
    pu.cu->affineType = puAbove->cu->affineType;
    if (puAbove->interDir != 2)
    {
      xInheritedAffineMv(pu, puAbove, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAbove->interDir != 1)
      {
        xInheritedAffineMv(pu, puAbove, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAbove->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAbove->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAbove->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAbove->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAbove->cu->altLMParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  //left
  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);
  const bool isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && CU::isInter(*puLeft->cu);
  if (isAvailableA1 && puLeft->cu->affine && (puLeft->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puLeft))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puLeft->cu->affineType;
    pu.cu->affineType = puLeft->cu->affineType;
    if (puLeft->interDir != 2)
    {
      xInheritedAffineMv(pu, puLeft, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puLeft->interDir != 1)
      {
        xInheritedAffineMv(pu, puLeft, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puLeft->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puLeft->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puLeft->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puLeft->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puLeft->cu->altLMParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  // above right
  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);
  const bool isAvailableB0 = puAboveRight && isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter(*puAboveRight->cu);
  if (isAvailableB0 && puAboveRight->cu->affine && (puAboveRight->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAboveRight))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAboveRight->cu->affineType;
    pu.cu->affineType = puAboveRight->cu->affineType;
    if (puAboveRight->interDir != 2)
    {
      xInheritedAffineMv(pu, puAboveRight, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAboveRight->interDir != 1)
      {
        xInheritedAffineMv(pu, puAboveRight, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAboveRight->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAboveRight->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAboveRight->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAboveRight->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAboveRight->cu->altLMParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  //left bottom
  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);
  bool isAvailableA0 = puLeftBottom && isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter(*puLeftBottom->cu);
  if (isAvailableA0 && puLeftBottom->cu->affine && (puLeftBottom->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puLeftBottom))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puLeftBottom->cu->affineType;
    pu.cu->affineType = puLeftBottom->cu->affineType;
    if (puLeftBottom->interDir != 2)
    {
      xInheritedAffineMv(pu, puLeftBottom, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puLeftBottom->interDir != 1)
      {
        xInheritedAffineMv(pu, puLeftBottom, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puLeftBottom->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puLeftBottom->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puLeftBottom->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puLeftBottom->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puLeftBottom->cu->altLMParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  // above left
  const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);
  bool  isAvailableB2 = puAboveLeft && isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel) && CU::isInter(*puAboveLeft->cu);
  if (isAvailableB2 && puAboveLeft->cu->affine && (puAboveLeft->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAboveLeft))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAboveLeft->cu->affineType;
    pu.cu->affineType = puAboveLeft->cu->affineType;
    if (puAboveLeft->interDir != 2)
    {
      xInheritedAffineMv(pu, puAboveLeft, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAboveLeft->interDir != 1)
      {
        xInheritedAffineMv(pu, puAboveLeft, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAboveLeft->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAboveLeft->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAboveLeft->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAboveLeft->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAboveLeft->cu->altLMParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  int offsetX = 0;
  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.Y().width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.Y().height >> 1;

  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] = { { 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;               offsetY = offsetY0 = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = offsetX1 = pu.Y().width + iNADistanceHor - 1; offsetY = offsetY1 = -iNADistanceVer - 1;                break;
      case 2:offsetX = offsetX2;                                     offsetY = offsetY1;                                      break;
      case 3:offsetX = offsetX0;                                     offsetY = offsetY2;                                      break;
      case 4:offsetX = offsetX0;                                     offsetY = offsetY1;                                      break;
      case 5:offsetX = -1;                                           offsetY = offsetY0;                                      break;
      case 6:offsetX = offsetX1;                                     offsetY = -1;                                            break;
      case 7:offsetX = offsetX0 >> 1;                                offsetY = offsetY0;                                      break;
      case 8:offsetX = offsetX1;                                     offsetY = offsetY1 >> 1;                                 break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && puNonAdjacent->cu->affine && (puNonAdjacent->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puNonAdjacent))
      {
        Mv cMv[2][3];
        affMrgCtx.affineType[cnt] = puNonAdjacent->cu->affineType;
        pu.cu->affineType = puNonAdjacent->cu->affineType;
        if (puNonAdjacent->interDir != 2)
        {
          xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_0, cMv[0]);
        }
        if (slice.isInterB())
        {
          if (puNonAdjacent->interDir != 1)
          {
            xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_1, cMv[1]);
          }
        }
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puNonAdjacent->refIdx[0]);
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puNonAdjacent->refIdx[1]);
        }
        affMrgCtx.interDirNeighbours[cnt] = puNonAdjacent->interDir;
        affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
        affMrgCtx.obmcFlags[cnt] = puNonAdjacent->cu->obmcFlag;
#endif
        affMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMParaUnit;
        if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
        {
          cnt++;
        }
      }
    }
  }

  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5] = { { 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate2[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap2[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;                                                         offsetY = offsetY2 + ((pu.Y().height + iNADistanceVer - 1 - offsetY2) >> 1); break;
      case 1:offsetX = offsetX2 + ((pu.Y().width + iNADistanceHor - 1 - offsetX2) >> 1);                       offsetY = offsetY0 = -iNADistanceVer - 1; break;
      case 2:offsetX = offsetX0;                                                                               offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3:offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1);                                                offsetY = offsetY0; break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && puNonAdjacent->cu->affine && (puNonAdjacent->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puNonAdjacent))
      {
        Mv cMv[2][3];
        affMrgCtx.affineType[cnt] = puNonAdjacent->cu->affineType;
        pu.cu->affineType = puNonAdjacent->cu->affineType;
        if (puNonAdjacent->interDir != 2)
        {
          xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_0, cMv[0]);
        }
        if (slice.isInterB())
        {
          if (puNonAdjacent->interDir != 1)
          {
            xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_1, cMv[1]);
          }
        }
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puNonAdjacent->refIdx[0]);
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puNonAdjacent->refIdx[1]);
        }
        affMrgCtx.interDirNeighbours[cnt] = puNonAdjacent->interDir;
        affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
        affMrgCtx.obmcFlags[cnt] = puNonAdjacent->cu->obmcFlag;
#endif
        affMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMParaUnit;
        if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
        {
          cnt++;
        }
      }
    }
  }

  affMrgCtx.numValidMergeCand = cnt;
  return;
}
#if INTER_LIC
void PU::getAltLMBRAffineMergeCand(const PredictionUnit &pu, AltLMAffineMergeCtx& affMrgCtx)
{
  const uint32_t         maxNumMergeCand = ALT_AFF_MRG_MAX_NUM_CANDS;
  const unsigned         plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const CodingStructure& cs = *pu.cs;
  const Slice&           slice = *pu.cs->slice;

  for (int i = 0; i < maxNumMergeCand; i++)
  {
    affMrgCtx.initAltLMAffMergeCtx(i);
  }

  int cnt = 0;

  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const Position posLB = pu.Y().bottomLeft();

  const PredictionUnit *puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);
  bool isAvailableB1 = puAbove && isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel) && CU::isInter(*puAbove->cu);
  if (isAvailableB1 && puAbove->cu->affine && (puAbove->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAbove, true))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAbove->cu->affineType;
    pu.cu->affineType = puAbove->cu->affineType;
    if (puAbove->interDir != 2)
    {
      xInheritedAffineMv(pu, puAbove, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAbove->interDir != 1)
      {
        xInheritedAffineMv(pu, puAbove, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAbove->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAbove->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAbove->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAbove->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAbove->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAbove->cu->altLMBRParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);
  const bool isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel) && CU::isInter(*puLeft->cu);
  if (isAvailableA1 && puLeft->cu->affine && (puLeft->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puLeft, true))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puLeft->cu->affineType;
    pu.cu->affineType = puLeft->cu->affineType;
    if (puLeft->interDir != 2)
    {
      xInheritedAffineMv(pu, puLeft, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puLeft->interDir != 1)
      {
        xInheritedAffineMv(pu, puLeft, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puLeft->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puLeft->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puLeft->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puLeft->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puLeft->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puLeft->cu->altLMBRParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puAboveRight = cs.getPURestricted(posRT.offset(1, -1), pu, pu.chType);
  const bool isAvailableB0 = puAboveRight && isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel) && CU::isInter(*puAboveRight->cu);
  if (isAvailableB0 && puAboveRight->cu->affine && (puAboveRight->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAboveRight, true))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAboveRight->cu->affineType;
    pu.cu->affineType = puAboveRight->cu->affineType;
    if (puAboveRight->interDir != 2)
    {
      xInheritedAffineMv(pu, puAboveRight, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAboveRight->interDir != 1)
      {
        xInheritedAffineMv(pu, puAboveRight, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAboveRight->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAboveRight->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAboveRight->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveRight->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAboveRight->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAboveRight->cu->altLMBRParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puLeftBottom = cs.getPURestricted(posLB.offset(-1, 1), pu, pu.chType);
  bool isAvailableA0 = puLeftBottom && isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel) && CU::isInter(*puLeftBottom->cu);
  if (isAvailableA0 && puLeftBottom->cu->affine && (puLeftBottom->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puLeftBottom, true))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puLeftBottom->cu->affineType;
    pu.cu->affineType = puLeftBottom->cu->affineType;
    if (puLeftBottom->interDir != 2)
    {
      xInheritedAffineMv(pu, puLeftBottom, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puLeftBottom->interDir != 1)
      {
        xInheritedAffineMv(pu, puLeftBottom, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puLeftBottom->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puLeftBottom->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puLeftBottom->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puLeftBottom->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puLeftBottom->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puLeftBottom->cu->altLMBRParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  const PredictionUnit *puAboveLeft = cs.getPURestricted(posLT.offset(-1, -1), pu, pu.chType);
  bool  isAvailableB2 = puAboveLeft && isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel) && CU::isInter(*puAboveLeft->cu);
  if (isAvailableB2 && puAboveLeft->cu->affine && (puAboveLeft->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puAboveLeft, true))
  {
    Mv cMv[2][3];
    affMrgCtx.affineType[cnt] = puAboveLeft->cu->affineType;
    pu.cu->affineType = puAboveLeft->cu->affineType;
    if (puAboveLeft->interDir != 2)
    {
      xInheritedAffineMv(pu, puAboveLeft, REF_PIC_LIST_0, cMv[0]);
    }
    if (slice.isInterB())
    {
      if (puAboveLeft->interDir != 1)
      {
        xInheritedAffineMv(pu, puAboveLeft, REF_PIC_LIST_1, cMv[1]);
      }
    }
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puAboveLeft->refIdx[0]);
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puAboveLeft->refIdx[1]);
    }
    affMrgCtx.interDirNeighbours[cnt] = puAboveLeft->interDir;
    affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puAboveLeft->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[cnt] = puAboveLeft->cu->obmcFlag;
#endif
    affMrgCtx.altLMParaNeighbours[cnt] = puAboveLeft->cu->altLMBRParaUnit;
    if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
    {
      cnt++;
    }
  }

  if (cnt == maxNumMergeCand)
  {
    return;
  }

  int offsetX = 0;
  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.Y().width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.Y().height >> 1;

  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] = { { 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 },{ 0, 1, 2, 3, 4, 5, 6, 7, 8 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;               offsetY = offsetY0 = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = offsetX1 = pu.Y().width + iNADistanceHor - 1; offsetY = offsetY1 = -iNADistanceVer - 1;                break;
      case 2:offsetX = offsetX2;                                     offsetY = offsetY1;                                      break;
      case 3:offsetX = offsetX0;                                     offsetY = offsetY2;                                      break;
      case 4:offsetX = offsetX0;                                     offsetY = offsetY1;                                      break;
      case 5:offsetX = -1;                                           offsetY = offsetY0;                                      break;
      case 6:offsetX = offsetX1;                                     offsetY = -1;                                            break;
      case 7:offsetX = offsetX0 >> 1;                                offsetY = offsetY0;                                      break;
      case 8:offsetX = offsetX1;                                     offsetY = offsetY1 >> 1;                                 break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && puNonAdjacent->cu->affine && (puNonAdjacent->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puNonAdjacent, true))
      {
        Mv cMv[2][3];
        affMrgCtx.affineType[cnt] = puNonAdjacent->cu->affineType;
        pu.cu->affineType = puNonAdjacent->cu->affineType;
        if (puNonAdjacent->interDir != 2)
        {
          xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_0, cMv[0]);
        }
        if (slice.isInterB())
        {
          if (puNonAdjacent->interDir != 1)
          {
            xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_1, cMv[1]);
          }
        }
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puNonAdjacent->refIdx[0]);
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puNonAdjacent->refIdx[1]);
        }
        affMrgCtx.interDirNeighbours[cnt] = puNonAdjacent->interDir;
        affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
        affMrgCtx.obmcFlags[cnt] = puNonAdjacent->cu->obmcFlag;
#endif
        affMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMBRParaUnit;
        if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
        {
          cnt++;
        }
      }
    }
  }

  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5] = { { 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 },{ 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && cnt < maxNumMergeCand; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width  * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate2[iDistanceIndex] && cnt < maxNumMergeCand; iNASPIdx++)
    {
      switch (idxMap2[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = offsetX0 = -iNADistanceHor - 1;                                                         offsetY = offsetY2 + ((pu.Y().height + iNADistanceVer - 1 - offsetY2) >> 1); break;
      case 1:offsetX = offsetX2 + ((pu.Y().width + iNADistanceHor - 1 - offsetX2) >> 1);                       offsetY = offsetY0 = -iNADistanceVer - 1; break;
      case 2:offsetX = offsetX0;                                                                               offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3:offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1);                                                offsetY = offsetY0; break;
      default: THROW("error!"); break;
      }

      const PredictionUnit *puNonAdjacent = cs.getPURestricted(posLT.offset(offsetX, offsetY), pu, pu.chType);

      bool isAvailableNonAdjacent = puNonAdjacent && isDiffMER(pu.lumaPos(), posLT.offset(offsetX, offsetY), plevel) && CU::isInter(*puNonAdjacent->cu);
      if (isAvailableNonAdjacent && puNonAdjacent->cu->affine && (puNonAdjacent->mergeType == MergeType::DEFAULT_N) && PU::isValidAltMergeCandidate(*puNonAdjacent, true))
      {
        Mv cMv[2][3];
        affMrgCtx.affineType[cnt] = puNonAdjacent->cu->affineType;
        pu.cu->affineType = puNonAdjacent->cu->affineType;
        if (puNonAdjacent->interDir != 2)
        {
          xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_0, cMv[0]);
        }
        if (slice.isInterB())
        {
          if (puNonAdjacent->interDir != 1)
          {
            xInheritedAffineMv(pu, puNonAdjacent, REF_PIC_LIST_1, cMv[1]);
          }
        }
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(cMv[0][mvNum], puNonAdjacent->refIdx[0]);
          affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(cMv[1][mvNum], puNonAdjacent->refIdx[1]);
        }
        affMrgCtx.interDirNeighbours[cnt] = puNonAdjacent->interDir;
        affMrgCtx.bcwIdx[cnt] = (affMrgCtx.interDirNeighbours[cnt] == 3) ? puNonAdjacent->cu->bcwIdx : BCW_DEFAULT;
#if ENABLE_OBMC
        affMrgCtx.obmcFlags[cnt] = puNonAdjacent->cu->obmcFlag;
#endif
        affMrgCtx.altLMParaNeighbours[cnt] = puNonAdjacent->cu->altLMBRParaUnit;
        if (affMrgCtx.xCheckSameAffMotion(pu, cnt))
        {
          cnt++;
        }
      }
    }
  }

  affMrgCtx.numValidMergeCand = cnt;
  return;
}
#endif
#endif
bool PU::checkDMVRCondition(const PredictionUnit& pu)
{
#if !MULTI_PASS_DMVR
  if (pu.cs->sps->getUseDMVR() && !pu.cs->picHeader->getDmvrDisabledFlag())
  {
    auto isScaledRef = [&](RefPicList listIdx)
    {
      const int refIdx = pu.refIdx[listIdx];
      return refIdx >= 0 && refIdx < MAX_NUM_ACTIVE_REF
             && pu.cu->slice->getRefPic(listIdx, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps);
    };

#if AMVP_MERGE_MODE
    return pu.mergeFlag && pu.mergeType == MergeType::DEFAULT_N && !pu.amvpMergeModeFlag[0] && !pu.amvpMergeModeFlag[1] && !pu.ciipFlag && !pu.cu->affine && !pu.mmvdMergeFlag
#else
    return pu.mergeFlag && pu.mergeType == MergeType::DEFAULT_N && !pu.ciipFlag && !pu.cu->affine && !pu.mmvdMergeFlag
#endif
      && !pu.cu->mmvdSkip && PU::isSimpleSymmetricBiPred(pu) && PU::dmvrBdofSizeCheck(pu)
      && !isScaledRef(REF_PIC_LIST_0) && !isScaledRef(REF_PIC_LIST_1)
#if INTER_LIC
      && !pu.cu->licFlag
      && !PU::isOppositeLIC(pu)
#endif
      ;
  }
  else
#endif
  {
    return false;
  }
}

#if AFFINE_DMVR
bool PU::checkDMVR4AffineCondition(const PredictionUnit& pu)
{
  if (pu.cs->sps->getUseDMVR() && !pu.cs->picHeader->getDmvrDisabledFlag())
  {
    auto isScaledRef = [&](RefPicList listIdx)
      {
        const int refIdx = pu.refIdx[listIdx];
        return refIdx >= 0 && refIdx < MAX_NUM_ACTIVE_REF
          && pu.cu->slice->getRefPic(listIdx, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps);
      };

    return pu.mergeFlag && pu.cu->affine && pu.mergeType == MergeType::DEFAULT_N && !pu.ciipFlag && !pu.mmvdMergeFlag
      && !pu.cu->mmvdSkip && PU::isSimpleSymmetricBiPred(pu)
#if SPEEDUP_AFFINE_DMVR
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      && ((pu.lheight() >= 16 && pu.lwidth() >= 16) || pu.affBMMergeFlag)
#else
      && pu.lheight() >= 16 && pu.lwidth() >= 16
#endif
#endif
      && !isScaledRef(REF_PIC_LIST_0) && !isScaledRef(REF_PIC_LIST_1)
#if INTER_LIC
      && !PU::isOppositeLIC(pu)
#endif
#if JVET_AG0276_NLIC
      && !pu.cu->altLMFlag
#endif
      ;
  }
  else
  {
    return false;
  }
}
bool PU::checkBDMVRCpmvRefinementPuUsage(const PredictionUnit& pu)
{
  // Different conditions for square and rectangular shapes
  if (pu.lwidth() == pu.lheight())
  {
    const int base32 = ((uint32_t)(pu.cs->picture->lwidth() * pu.cs->picture->lheight() * 0.000010558 + 60)) >> 5;
    const int maxSquareCuSizeABDMVR = std::max(32, std::min(base32 << 5, 128));

    if (pu.lwidth() > maxSquareCuSizeABDMVR)
    {
      return false;
    }
  }
  else
  {
    const int base32 = ((uint32_t)(pu.cs->picture->lwidth() * pu.cs->picture->lheight() * 0.0000100751 + 44)) >> 5;
    const int maxRectCuSizeABDMVR = std::max(32, std::min(base32 << 5, 128));
    const int maxRectCuSizeRatio = 8;
    uint32_t maxLength = std::max(pu.lwidth(), pu.lheight());
    uint32_t minLength = std::min(pu.lwidth(), pu.lheight());

    if (maxLength > maxRectCuSizeABDMVR)
    {
      return false;
    }
    if (maxLength / minLength >= maxRectCuSizeRatio)
    {
      return false;
    }
  }
  return true;
}
#if JVET_AG0135_AFFINE_CIIP
bool PU::checkDMVR4CIIPAffineCondition(const PredictionUnit & pu)
{
#if MULTI_HYP_PRED
  if (pu.numAddHyps != 0)
  {
    return false;
  }
#endif
  if (pu.cs->sps->getUseDMVR() && !pu.cs->picHeader->getDmvrDisabledFlag())
  {
    auto isScaledRef = [&](RefPicList listIdx)
    {
      const int refIdx = pu.refIdx[listIdx];
      return refIdx >= 0 && refIdx < MAX_NUM_ACTIVE_REF
        && pu.cu->slice->getRefPic(listIdx, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps);
    };

    return pu.mergeFlag && pu.cu->affine && pu.mergeType == MergeType::DEFAULT_N && !pu.mmvdMergeFlag
      && !pu.cu->mmvdSkip && PU::isSimpleSymmetricBiPred(pu)
#if SPEEDUP_AFFINE_DMVR
      && pu.lheight() >= 16 && pu.lwidth() >= 16
#endif
      && !isScaledRef(REF_PIC_LIST_0) && !isScaledRef(REF_PIC_LIST_1)
#if JVET_AG0276_NLIC
      && !pu.cu->altLMFlag
#endif
      ;
  }
  else
  {
    return false;
  }
}
#endif
#endif

#if MULTI_PASS_DMVR
bool PU::checkBDMVRCondition(const PredictionUnit& pu)
{
  if (pu.cs->sps->getUseDMVR() && !pu.cs->picHeader->getDmvrDisabledFlag())
  {
    if (CU::isIBC(*pu.cu))
    {
      return false;
    }
    const int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
    const int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

    const WPScalingParam* wp0 = pu.cu->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
    const WPScalingParam* wp1 = pu.cu->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);

#if AMVP_MERGE_MODE
    return ((pu.mergeFlag && pu.mergeType == MergeType::DEFAULT_N) || (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])) && !pu.ciipFlag && !pu.cu->affine && !pu.mmvdMergeFlag
#else
    return pu.mergeFlag && pu.mergeType == MergeType::DEFAULT_N && !pu.ciipFlag && !pu.cu->affine && !pu.mmvdMergeFlag
#endif
      && !pu.cu->mmvdSkip
#if MULTI_PASS_DMVR_EXTENSION
#if JVET_AL0081_BDOF_LDB_MV_REFINE
      && ((PU::isSimpleSymmetricBiPred(pu) || (PU::isSimpleSymmetricGenBiPred(pu) && !pu.cu->geoFlag)) || (PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag && PU::getLdbMvRefineMode(pu) != 0))
#else
      && (PU::isSimpleSymmetricBiPred(pu) || (PU::isSimpleSymmetricGenBiPred(pu) && !pu.cu->geoFlag))
#endif
#else
      && PU::isSimpleSymmetricBiPred(pu)
#endif
#if !MULTI_PASS_DMVR_EXTENSION
      && (pu.cu->bcwIdx == BCW_DEFAULT)
#endif
      && !WPScalingParam::isWeighted(wp0) && !WPScalingParam::isWeighted(wp1)
#if INTER_LIC
      && (pu.cu->geoFlag || pu.cu->affine ? !pu.cu->licFlag : true)
      && !PU::isOppositeLIC(pu)
#if JVET_AG0276_NLIC
      && !pu.cu->altLMFlag
#endif
#endif
      ;
  }
  else
  {
    return false;
  }
}
#endif

static int xGetDistScaleFactor(const int &currPoc, const int &currRefPoc, const int &colPoc, const int &colRefPoc)
{
  const int diffPocD = colPoc - colRefPoc;
  const int diffPocB = currPoc - currRefPoc;

  if (diffPocD == diffPocB)
  {
    return 4096;
  }
  else
  {
    const int tdB   = Clip3(-128, 127, diffPocB);
    const int tdD   = Clip3(-128, 127, diffPocD);
    const int x     = (0x4000 + abs(tdD / 2)) / tdD;
    const int scale = Clip3(-4096, 4095, (tdB * x + 32) >> 6);
    return scale;
  }
}

int convertMvFixedToFloat(int32_t val)
{
  const int sign  = val >> 31;
  const int scale = floorLog2((val ^ sign) | MV_MANTISSA_UPPER_LIMIT) - (MV_MANTISSA_BITCOUNT - 1);

  int exponent;
  int mantissa;
  if (scale >= 0)
  {
    int round = (1 << scale) >> 1;
    int n     = (val + round) >> scale;
    exponent  = scale + ((n ^ sign) >> (MV_MANTISSA_BITCOUNT - 1));
    mantissa  = (n & MV_MANTISSA_UPPER_LIMIT) | (sign * (1 << (MV_MANTISSA_BITCOUNT - 1)));
  }
  else
  {
    exponent = 0;
    mantissa = val;
  }

  return exponent | (mantissa * (1 << MV_EXPONENT_BITCOUNT));
}

int convertMvFloatToFixed(int val)
{
  const int exponent = val & MV_EXPONENT_MASK;
  const int mantissa = val >> MV_EXPONENT_BITCOUNT;
  return exponent == 0 ? mantissa : (mantissa ^ MV_MANTISSA_LIMIT) * (1 << (exponent - 1));
}

int roundMvComp(int x)
{
  return convertMvFloatToFixed(convertMvFixedToFloat(x));
}

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
int PU::getRoundMvComp(int x)
{
  return roundMvComp(x);
}
#endif
int PU::getDistScaleFactor(const int &currPOC, const int &currRefPOC, const int &colPOC, const int &colRefPOC)
{
  return xGetDistScaleFactor(currPOC, currRefPOC, colPOC, colRefPOC);
}

void PU::getInterMMVDMergeCandidates(const PredictionUnit &pu, MergeCtx &mrgCtx)
{
  int k;
  int currBaseNum = 0;
  const uint16_t maxNumMergeCand = mrgCtx.numValidMergeCand;

#if GDR_ENABLED
  const CodingStructure &cs = *pu.cs;
  const bool             isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
#endif

#if GDR_ENABLED
  for (int k = 0; k < MmvdIdx::BASE_MV_NUM; k++)
  {
    mrgCtx.mmvdSolid[k][0] = true;
    mrgCtx.mmvdSolid[k][1] = true;
    mrgCtx.mmvdValid[k][0] = true;
    mrgCtx.mmvdValid[k][1] = true;
  }
#endif
  for (k = 0; k < maxNumMergeCand; k++)
  {
    for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
    {
      const int refIdx                  = mrgCtx.mvFieldNeighbours[k][l].refIdx;
      mrgCtx.mmvdBaseMv[currBaseNum][l] = refIdx >= 0 ? mrgCtx.mvFieldNeighbours[k][l] : MvField(Mv(0, 0), -1);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        mrgCtx.mmvdSolid[currBaseNum][l] = refIdx < 0 || mrgCtx.mvSolid[k][l];
      }
#endif
    }

    mrgCtx.mmvdUseAltHpelIf[currBaseNum] = mrgCtx.useAltHpelIf[k];

    currBaseNum++;

    if (currBaseNum == MmvdIdx::BASE_MV_NUM)
    {
      break;
    }
  }
}

bool PU::getColocatedMVP(const PredictionUnit &pu, const RefPicList &eRefPicList, const Position &_pos, Mv& rcMv,
#if !JVET_Y0134_TMVP_REFPIC
                         const
#endif
                         int &refIdx
                        , bool sbFlag
#if JVET_Y0134_TMVP_REFPIC
                        , bool adaptiveRefPic
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                        , RefineTmvpTmvpFirstPassParams* refineTmvpFirstPassParams
#endif

)
{
  // don't perform MV compression when generally disabled or subPuMvp is used
  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask  = ~( scale - 1 );

  const Position pos = Position{ PosType( _pos.x & mask ), PosType( _pos.y & mask ) };

  const Slice &slice = *pu.cs->slice;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  const int tmvpRefinedMvPosIdx = (pos.x >> 2) + ((pos.y * pu.cs->picture->getPicWidthInLumaSamples()) >> 4);
  CodingStructure* refineTmvpCurPicCs = slice.getPic()->cs;
  if (refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] == MAX_INT - 1)
  {
    return false;
  }
#endif

  // use coldir.
  const Picture* const pColPic = slice.getRefPic(RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0), slice.getColRefIdx());

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  if (refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] == MAX_INT)
  {
    if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
    {
      refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = MAX_INT - 1;
      return false;
    }
    // Check the position of colocated block is within a subpicture
    const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
    if (curSubPic.getTreatedAsPicFlag())
    {
      if (!curSubPic.isContainingPos(pos))
      {
        refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = MAX_INT - 1;
        return false;
      }
    }
  }
#else
  if ( !pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
  {
    return false;
  }

  // Check the position of colocated block is within a subpicture
  const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
  if (curSubPic.getTreatedAsPicFlag())
  {
    if (!curSubPic.isContainingPos(pos))
    {
      return false;
    }
  }
#endif
  RefPicList eColRefPicList = slice.getCheckLDC() ? eRefPicList : RefPicList(slice.getColFromL0Flag());

  const MotionInfo& mi = pColPic->cs->getMotionInfo( pos );

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  if (refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] == MAX_INT)
  {
    if( !mi.isInter )
    {
      refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = MAX_INT - 1;
      return false;
    }
    if (mi.isIBCmot)
    {
      refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = MAX_INT - 1;
      return false;
    }
    if (CU::isIBC(*pu.cu))
    {
      refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = MAX_INT - 1;
      return false;
    }
    refineTmvpCurPicCs->tmvpRefinedAvailable[0/*col*/][tmvpRefinedMvPosIdx] = 0;
  }
#else
  if( !mi.isInter )
  {
    return false;
  }
  if (mi.isIBCmot)
  {
    return false;
  }
  if (CU::isIBC(*pu.cu))
  {
    return false;
  }
#endif
  int colRefIdx = mi.refIdx[eColRefPicList];

  if (sbFlag && !slice.getCheckLDC())
  {
    eColRefPicList = eRefPicList;
    colRefIdx      = mi.refIdx[eColRefPicList];
    if (colRefIdx < 0)
    {
      return false;
    }
  }
  else
  {
    if (colRefIdx < 0)
    {
      eColRefPicList = RefPicList(1 - eColRefPicList);
      colRefIdx      = mi.refIdx[eColRefPicList];

      if (colRefIdx < 0)
      {
        return false;
      }
    }
  }

  const Slice *pColSlice = nullptr;

  for( const auto s : pColPic->slices )
  {
    if( s->getIndependentSliceIdx() == mi.sliceIdx )
    {
      pColSlice = s;
      break;
    }
  }

  CHECK( pColSlice == nullptr, "Slice segment not found" );

  const Slice &colSlice = *pColSlice;

#if JVET_Y0134_TMVP_REFPIC
  if (adaptiveRefPic && slice.getCheckLDC())
  {
    refIdx = slice.getTmvpRefIdx(mi.sliceIdx, eColRefPicList, eRefPicList, colRefIdx);
    if (refIdx == -1)
    {
      refIdx = 0;
    }
  }
#endif

  const bool isCurrRefLongTerm = slice.getRefPic(eRefPicList, refIdx)->longTerm;
  const bool isColRefLongTerm  = colSlice.getIsUsedAsLongTerm(eColRefPicList, colRefIdx);

  if (isCurrRefLongTerm != isColRefLongTerm)
  {
    return false;
  }


  // Scale the vector.
  Mv cColMv = mi.mv[eColRefPicList];
  cColMv.setHor(roundMvComp(cColMv.getHor()));
  cColMv.setVer(roundMvComp(cColMv.getVer()));

  if (isCurrRefLongTerm /*|| isColRefLongTerm*/)
  {
    rcMv = cColMv;
    rcMv.clipToStorageBitDepth();
  }
  else
  {
    const int currPOC    = slice.getPOC();
    const int colPOC     = colSlice.getPOC();
    const int colRefPOC  = colSlice.getRefPOC(eColRefPicList, colRefIdx);
    const int currRefPOC = slice.getRefPic(eRefPicList, refIdx)->getPOC();
    const int distscale  = xGetDistScaleFactor(currPOC, currRefPOC, colPOC, colRefPOC);

    if (distscale == 4096)
    {
      rcMv = cColMv;
      rcMv.clipToStorageBitDepth();
    }
    else
    {
      rcMv = cColMv.getScaledMv(distscale);
    }
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    if (refineTmvpFirstPassParams != nullptr)
    {
      if ((colPOC - currRefPOC) * (colRefPOC - currRefPOC) != 0)
      {
        // do refinement
        refineTmvpFirstPassParams->refineTmvpNeedDoRefine  = true;
        refineTmvpFirstPassParams->refineTmvpColRefPicList = eColRefPicList;
        refineTmvpFirstPassParams->refineTmvpColRefPOC     = colRefPOC;
        refineTmvpFirstPassParams->refineTmvpMiPtr         = &mi;
        refineTmvpFirstPassParams->refineTmvpPos           = _pos;
        refineTmvpFirstPassParams->refineTmvpRefList       = eRefPicList;
        refineTmvpFirstPassParams->refineTmvpRefIdx        = refIdx;
        refineTmvpFirstPassParams->refineTmvpCol           = 0;
        refineTmvpFirstPassParams->refineTmvpSbFlag        = sbFlag;
        refineTmvpFirstPassParams->refineTmvpTargetRefIdx  = TMVP_REFINE_OFF_SET_TARGET_REF_IDX - refIdx;
      }
    }
#endif
  }

  return true;
}


bool PU::isDiffMER(const Position &pos1, const Position &pos2, const unsigned plevel)
{
  const unsigned xN = pos1.x;
  const unsigned yN = pos1.y;
  const unsigned xP = pos2.x;
  const unsigned yP = pos2.y;

  if ((xN >> plevel) != (xP >> plevel))
  {
    return true;
  }

  if ((yN >> plevel) != (yP >> plevel))
  {
    return true;
  }

  return false;
}

bool PU::addNeighborMv(const Mv& currMv, static_vector<Mv, IBC_NUM_CANDIDATES>& neighborMvs)
{
  for (const auto& cand : neighborMvs)
  {
    if (currMv == cand)
    {
      return false;
    }
  }
  neighborMvs.push_back(currMv);
  return true;
}

void PU::getIbcMVPsEncOnly(PredictionUnit &pu, static_vector<Mv, IBC_NUM_CANDIDATES>& mvPred)
{
  const PreCalcValues   &pcv = *pu.cs->pcv;
  const int  cuWidth = pu.blocks[COMPONENT_Y].width;
  const int  cuHeight = pu.blocks[COMPONENT_Y].height;
  const int  log2UnitWidth = floorLog2(pcv.minCUWidth);
  const int  log2UnitHeight = floorLog2(pcv.minCUHeight);
  const int  totalAboveUnits = (cuWidth >> log2UnitWidth) + 1;
  const int  totalLeftUnits = (cuHeight >> log2UnitHeight) + 1;

  Position posLT = pu.Y().topLeft();

  // above-left
  const PredictionUnit *aboveLeftPU = pu.cs->getPURestricted(posLT.offset(-1, -1), pu, ChannelType::LUMA);
  if (aboveLeftPU && CU::isIBC(*aboveLeftPU->cu))
  {
    addNeighborMv(aboveLeftPU->bv, mvPred);
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (aboveLeftPU->interDir == 3)
    {
      Mv bv = aboveLeftPU->mv[REF_PIC_LIST_1];
      bv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
      addNeighborMv(bv, mvPred);
    }
#endif
  }

  // above neighbors
  for (uint32_t dx = 0; dx < totalAboveUnits && mvPred.size() < mvPred.max_size(); dx++)
  {
    const PredictionUnit *tmpPU =
      pu.cs->getPURestricted(posLT.offset((dx << log2UnitWidth), -1), pu, ChannelType::LUMA);
    if (tmpPU && CU::isIBC(*tmpPU->cu))
    {
      addNeighborMv(tmpPU->bv, mvPred);
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (tmpPU->interDir == 3)
      {
        Mv bv = tmpPU->mv[REF_PIC_LIST_1];
        bv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
        addNeighborMv(bv, mvPred);
      }
#endif
    }
  }

  // left neighbors
  for (uint32_t dy = 0; dy < totalLeftUnits && mvPred.size() < mvPred.max_size(); dy++)
  {
    const PredictionUnit *tmpPU =
      pu.cs->getPURestricted(posLT.offset(-1, (dy << log2UnitHeight)), pu, ChannelType::LUMA);
    if (tmpPU && CU::isIBC(*tmpPU->cu))
    {
      addNeighborMv(tmpPU->bv, mvPred);
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (tmpPU->interDir == 3)
      {
        Mv bv = tmpPU->mv[REF_PIC_LIST_1];
        bv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
        addNeighborMv(bv, mvPred);
      }
#endif
    }
  }

  size_t numAvaiCandInLUT = pu.cs->motionLut.lutIbc.size();
  for (uint32_t cand = 0; cand < numAvaiCandInLUT && mvPred.size() < mvPred.max_size(); cand++)
  {
    MotionInfo neibMi = pu.cs->motionLut.lutIbc[cand];
    addNeighborMv(neibMi.bv, mvPred);
  }

  std::array<bool, IBC_NUM_CANDIDATES> isBvCandDerived;
  isBvCandDerived.fill(false);

  auto curNbPred = mvPred.size();
  if (curNbPred < mvPred.max_size())
  {
    do
    {
      curNbPred = mvPred.size();
      for (uint32_t idx = 0; idx < curNbPred && mvPred.size() < mvPred.max_size(); idx++)
      {
        if (!isBvCandDerived[idx])
        {
          Mv derivedBv;
#if JVET_AE0169_BIPREDICTIVE_IBC
          Mv derivedBvL1 = Mv();
#endif
          if (getDerivedBV(pu, mvPred[idx], derivedBv
#if JVET_AE0169_BIPREDICTIVE_IBC
                         , derivedBvL1
#endif
          ))
          {
            addNeighborMv(derivedBv, mvPred);
#if JVET_AE0169_BIPREDICTIVE_IBC
            if (mvPred.size() < mvPred.max_size() && derivedBvL1 != Mv())
            {
              addNeighborMv(derivedBvL1, mvPred);
            }
#endif
          }
          isBvCandDerived[idx] = true;
        }
      }
    } while (mvPred.size() > curNbPred && mvPred.size() < mvPred.max_size());
  }
}

bool PU::getDerivedBV(PredictionUnit &pu, const Mv& currentMv, Mv& derivedMv
#if JVET_AE0169_BIPREDICTIVE_IBC
                    , Mv& derivedMvL1
#endif
)
{
  int   cuPelX = pu.lumaPos().x;
  int   cuPelY = pu.lumaPos().y;
  int rX = cuPelX + currentMv.getHor();
  int rY = cuPelY + currentMv.getVer();
  int offsetX = currentMv.getHor();
  int offsetY = currentMv.getVer();

  if( rX < 0 || rY < 0 || rX >= pu.cs->slice->getPPS()->getPicWidthInLumaSamples() || rY >= pu.cs->slice->getPPS()->getPicHeightInLumaSamples() )
  {
    return false;
  }

  const PredictionUnit *neibRefPU = nullptr;
  neibRefPU = pu.cs->getPURestricted(pu.lumaPos().offset(offsetX, offsetY), pu, ChannelType::LUMA);

  bool isIBC = (neibRefPU) ? CU::isIBC(*neibRefPU->cu) : 0;
  if (isIBC)
  {
    derivedMv = neibRefPU->bv;
    derivedMv += currentMv;
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (neibRefPU->interDir == 3)
    {
      derivedMvL1 = neibRefPU->mv[REF_PIC_LIST_1];
      derivedMvL1.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
      derivedMvL1 += currentMv;
    }
#endif
  }
  return isIBC;
}


/**
 * Constructs a list of candidates for IBC AMVP (See specification, section "Derivation process for motion vector predictor candidates")
 */
void PU::fillIBCMvpCand(PredictionUnit &pu, AMVPInfo &amvpInfo
#if JVET_AE0169_BIPREDICTIVE_IBC
                      , MergeCtx* returnMergeCtxUsedInMvpDerivation
#endif
)
{
  amvpInfo.numCand = 0;
#if JVET_AE0169_BIPREDICTIVE_IBC
  MergeCtx _mergeCtx;
  MergeCtx& mergeCtx = returnMergeCtxUsedInMvpDerivation == nullptr ? _mergeCtx : *returnMergeCtxUsedInMvpDerivation;
#else
  MergeCtx mergeCtx;
#endif
  PU::getIBCMergeCandidates(pu, mergeCtx, AMVP_MAX_NUM_CANDS - 1);

#if JVET_AA0070_RRIBC
  auto bvType = pu.getBvType();
#endif
  for (int candIdx = 0; candIdx < AMVP_MAX_NUM_CANDS; candIdx++)
  {
    amvpInfo.mvCand[candIdx] = mergeCtx.mvFieldNeighbours[candIdx][0].mv;
    amvpInfo.mvCand[candIdx].roundIbcPrecInternal2Amvr(pu.cu->imv);
#if JVET_AA0070_RRIBC
    amvpInfo.mvCand[candIdx].regulateMv(bvType);
#endif
  }

  amvpInfo.numCand = AMVP_MAX_NUM_CANDS;
}

/** Constructs a list of candidates for AMVP (See specification, section "Derivation process for motion vector predictor
 * candidates") \param uiPartIdx \param uiPartAddr \param eRefPicList \param refIdx \param pInfo
 */
void PU::fillMvpCand(PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx, AMVPInfo &amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                   , InterPrediction* interPred
#endif
#if MULTI_HYP_PRED
                   , bool amvp4Mhp
#endif
)
{
  CodingStructure &cs = *pu.cs;

  AMVPInfo *pInfo = &amvpInfo;

#if ENABLE_AMVP_INFO_CACHE
  pInfo->init();
#else
  pInfo->numCand = 0;
#endif

  if (refIdx < 0)
  {
    return;
  }

#if MULTI_HYP_PRED && JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  interPred = amvp4Mhp ? nullptr : interPred;
#endif
#if ENABLE_AMVP_INFO_CACHE
#if MULTI_HYP_PRED
  if (!amvp4Mhp)
  {
#endif
  if (EncAmvpBuf::readAmvpInfo(amvpInfo, pu, eRefPicList, refIdx, interPred)
    )
  {
    return;
  }
#if MULTI_HYP_PRED
  }
#endif
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif

  //-- Get Spatial MV
  Position posLT = pu.Y().topLeft();
  Position posRT = pu.Y().topRight();
  Position posLB = pu.Y().bottomLeft();

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool &allCandSolidInAbove = amvpInfo.allCandSolidInAbove;
#endif
  {
    bool added = addMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, *pInfo);

    if (!added)
    {
      added = addMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_LEFT, *pInfo);
    }
  }

  // Above predictor search
  {
    bool added = addMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, *pInfo);

    if (!added)
    {
      added = addMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE, *pInfo);

      if (!added)
      {
        addMVPCandUnscaled( pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, *pInfo );
      }
    }
  }

  for( int i = 0; i < pInfo->numCand; i++ )
  {
    pInfo->mvCand[i].roundTransPrecInternal2Amvr(pu.cu->imv);
  }

  if( pInfo->numCand == 2 )
  {
    if( pInfo->mvCand[0] == pInfo->mvCand[1] )
    {
      pInfo->numCand = 1;
    }
  }

  if (cs.picHeader->getEnableTMVPFlag() && pInfo->numCand < AMVP_MAX_NUM_CANDS
#if !INTER_RM_SIZE_CONSTRAINTS
     && (pu.lumaSize().width + pu.lumaSize().height > 12)
#endif
    )
  {
    // Get Temporal Motion Predictor
    const int refIdxCol = refIdx;

    Position posRB = pu.Y().bottomRight().offset(-3, -3);

    const PreCalcValues& pcv = *cs.pcv;

    Position posC0;
    bool C0Avail = false;
    Position posC1 = pu.Y().center();
    Mv cColMv;

    bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
    const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
    if (curSubPic.getTreatedAsPicFlag())
    {
      boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
                      (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
    }
    if (boundaryCond)
    {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
      int posYInCtu = posRB.y & pcv.maxCUHeightMask;
      if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
      {
        posC0 = posRB.offset(4, 4);
        C0Avail = true;
      }
    }
#if JVET_Y0134_TMVP_REFPIC
    int colRefIdx = refIdxCol;
#endif
    if ((C0Avail && getColocatedMVP(pu, eRefPicList, posC0, cColMv
#if JVET_Y0134_TMVP_REFPIC
        , colRefIdx
#else
        , refIdxCol
#endif
        , false
#if JVET_Y0134_TMVP_REFPIC
        , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        , &refineTmvpFirstPassParams
#endif
        ))
        || getColocatedMVP(pu, eRefPicList, posC1, cColMv
#if JVET_Y0134_TMVP_REFPIC
            , colRefIdx
#else
            , refIdxCol
#endif
            , false
#if JVET_Y0134_TMVP_REFPIC
            , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            ))
    {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      if (interPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
      {
        int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
        interPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
          , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
          &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
          refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
      }
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Mv   ccMv;
        bool posC0inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
        bool posC1inCurPicSolid = cs.isClean(posC1, ChannelType::LUMA);
        bool posC0inRefPicSolid = cs.isClean(posC0, REF_PIC_LIST_0, refIdxCol);
        bool posC1inRefPicSolid = cs.isClean(posC1, REF_PIC_LIST_0, refIdxCol);
#if JVET_Y0134_TMVP_REFPIC
        colRefIdx = refIdxCol;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
        bool isMVP0exist = C0Avail && getColocatedMVP(pu, eRefPicList, posC0, ccMv
#if JVET_Y0134_TMVP_REFPIC
            , colRefIdx
#else
            , refIdxCol
#endif
            , false
#if JVET_Y0134_TMVP_REFPIC
            , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            );

        Position pos = isMVP0exist ? posC0 : posC1;
        pInfo->mvPos[pInfo->numCand]   = pos;
        pInfo->mvType[pInfo->numCand]  = isMVP0exist ? MVP_TMVP_C0 : MVP_TMVP_C1;
        pInfo->mvSolid[pInfo->numCand] = allCandSolidInAbove && (isMVP0exist ? (posC0inCurPicSolid && posC0inRefPicSolid) : (posC1inCurPicSolid && posC1inRefPicSolid));
        allCandSolidInAbove = allCandSolidInAbove && pInfo->mvSolid[pInfo->numCand];
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (interPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          interPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , ccMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif
      }
#endif
      cColMv.roundTransPrecInternal2Amvr(pu.cu->imv);
      pInfo->mvCand[pInfo->numCand++] = cColMv;
    }
  }

  if (pInfo->numCand < AMVP_MAX_NUM_CANDS)
  {
    Picture* currRefPic = cs.slice->getRefPic(eRefPicList, refIdx);
    addAMVPHMVPCand(pu, eRefPicList, currRefPic, *pInfo);
  }

  if (pInfo->numCand > AMVP_MAX_NUM_CANDS)
  {
    pInfo->numCand = AMVP_MAX_NUM_CANDS;
  }

  while (pInfo->numCand < AMVP_MAX_NUM_CANDS)
  {
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      pInfo->mvType[pInfo->numCand] = MVP_ZERO;
      allCandSolidInAbove = pInfo->mvSolid[pInfo->numCand] = true && allCandSolidInAbove;
    }
#endif
    pInfo->mvCand[pInfo->numCand] = Mv( 0, 0 );
    pInfo->numCand++;
  }

  for (Mv &mv : pInfo->mvCand)
  {
    mv.roundTransPrecInternal2Amvr(pu.cu->imv);
  }

#if AMVP_MERGE_MODE
  if (PU::isAmvpMergeMode(pu))
  {
    amvpInfo.convToAmvpMerge();
  }
#endif
#if ENABLE_AMVP_INFO_CACHE
#if MULTI_HYP_PRED
  if (!amvp4Mhp)
#endif
  EncAmvpBuf::writeAmvpInfo(amvpInfo, pu, eRefPicList, refIdx, interPred);
#endif
}

bool PU::addAffineMVPCandUnscaled( const PredictionUnit &pu, const RefPicList &refPicList, const int &refIdx, const Position &pos, const MvpDir &dir, AffineAMVPInfo &affiAMVPInfo
#if GPM_EXTENSION || (AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP)
  , int aiNeibeInherited[5]
  , bool checkAffGPM
#endif
)
{
  CodingStructure &cs = *pu.cs;
  const PredictionUnit *neibPU = nullptr;
  Position neibPos;

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
#endif
  switch ( dir )
  {
  case MD_LEFT:
    neibPos = pos.offset( -1, 0 );
    break;
  case MD_ABOVE:
    neibPos = pos.offset( 0, -1 );
    break;
  case MD_ABOVE_RIGHT:
    neibPos = pos.offset( 1, -1 );
    break;
  case MD_BELOW_LEFT:
    neibPos = pos.offset( -1, 1 );
    break;
  case MD_ABOVE_LEFT:
    neibPos = pos.offset( -1, -1 );
    break;
  default:
    break;
  }

  neibPU = cs.getPURestricted( neibPos, pu, pu.chType );

#if GPM_EXTENSION
  if (neibPU == nullptr || !CU::isInter(*neibPU->cu))
  {
    return false;
  }
  if (!checkAffGPM && !neibPU->isAffineBlock())
  {
    return false;
  }
  if (checkAffGPM && !neibPU->cu->geoFlag)
  {
    return false;
  }
#else
  if (neibPU == nullptr || !neibPU->isAffineBlock())
  {
    return false;
  }
#endif

  Mv outputAffineMv[3];
#if GDR_ENABLED
  bool     outputAffineMvSolid[3];
  MvpType  outputAffineMvType[3];
  Position outputAffineMvPos[3];
#endif
  const MotionInfo& neibMi = neibPU->getMotionInfo( neibPos );

#if GPM_EXTENSION
  int gpmPartIdx = neibMi.gpmPartIdx;
  PredictionUnit tmpPU;
  const PredictionUnit* neibPUSaved = neibPU;
  if (checkAffGPM)
  {
    if (gpmPartIdx == -1)
    {
      return false;
    }

    if (!neibPU->gpmAffFlag[gpmPartIdx])
    {
      return false;
    }
    tmpPU = *neibPU;
  }
#endif

  const int        currRefPOC = cs.slice->getRefPic( refPicList, refIdx )->getPOC();
  const RefPicList refPicList2nd = (refPicList == REF_PIC_LIST_0) ? REF_PIC_LIST_1 : REF_PIC_LIST_0;

  for ( int predictorSource = 0; predictorSource < 2; predictorSource++ ) // examine the indicated reference picture list, then if not available, examine the other list.
  {
    const RefPicList eRefPicListIndex = (predictorSource == 0) ? refPicList : refPicList2nd;

#if GPM_EXTENSION
    neibPU = neibPUSaved;
    int neibRefIdx = neibMi.refIdx[eRefPicListIndex];
    if (checkAffGPM)
    {
      neibRefIdx = pu.gpmPartRefIdx[gpmPartIdx][eRefPicListIndex];
      if (neibRefIdx == -1 || pu.cu->slice->getRefPOC(eRefPicListIndex, neibRefIdx) != currRefPOC)
      {
        continue;
      }
    }
    else if (((neibPU->interDir & (eRefPicListIndex + 1)) == 0) || pu.cu->slice->getRefPOC(eRefPicListIndex, neibRefIdx) != currRefPOC)
    {
      continue;
    }
#else
    const int        neibRefIdx = neibMi.refIdx[eRefPicListIndex];

    if ( ((neibPU->interDir & (eRefPicListIndex + 1)) == 0) || pu.cu->slice->getRefPOC( eRefPicListIndex, neibRefIdx ) != currRefPOC )
    {
      continue;
    }
#endif


#if GPM_EXTENSION
    AffineModel nbOrgAffineType = AffineModel::NUM;
    if (checkAffGPM)
    {
      nbOrgAffineType = tmpPU.cu->affineType;
      tmpPU.refIdx[eRefPicListIndex] = neibRefIdx;
      tmpPU.interDir = eRefPicListIndex + 1;
      tmpPU.mvAffi[eRefPicListIndex][0] = neibPU->gpmPartmvAffi[gpmPartIdx][eRefPicListIndex][0];
      tmpPU.mvAffi[eRefPicListIndex][1] = neibPU->gpmPartmvAffi[gpmPartIdx][eRefPicListIndex][1];
      tmpPU.mvAffi[eRefPicListIndex][2] = neibPU->gpmPartmvAffi[gpmPartIdx][eRefPicListIndex][2];
      tmpPU.cu->affineType = neibPU->gpmPartAffType[gpmPartIdx];
      neibPU = &tmpPU;
    }
#endif

#if GDR_ENABLED
    // note : get MV from neihgbor of neibPu (LB, RB) and save to outputAffineMv
    if (isEncodeGdrClean)
    {
      xInheritedAffineMv(pu, neibPU, eRefPicListIndex, outputAffineMv, outputAffineMvSolid, outputAffineMvType, outputAffineMvPos);
    }
    else
    {
      xInheritedAffineMv(pu, neibPU, eRefPicListIndex, outputAffineMv);
    }
#else
    xInheritedAffineMv( pu, neibPU, eRefPicListIndex, outputAffineMv );
#endif


#if GPM_EXTENSION
    if (checkAffGPM)
    {
      tmpPU.cu->affineType = nbOrgAffineType;
    }
#endif

    outputAffineMv[0].roundAffinePrecInternal2Amvr(pu.cu->imv);
    outputAffineMv[1].roundAffinePrecInternal2Amvr(pu.cu->imv);
    affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand] = outputAffineMv[0];
    affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand] = outputAffineMv[1];
#if GDR_ENABLED
    bool neighClean = true;

    if (isEncodeGdrClean)
    {
      neighClean = cs.isClean(neibPU->Y().pos(), ChannelType::LUMA);

      affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = neighClean && outputAffineMvSolid[0];
      affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = neighClean && outputAffineMvSolid[1];

      affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand]  = outputAffineMvType[0];
      affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand]  = outputAffineMvType[1];

      affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand]   = outputAffineMvPos[0];
      affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand]   = outputAffineMvPos[1];
    }
#endif
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      outputAffineMv[2].roundAffinePrecInternal2Amvr(pu.cu->imv);
      affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand] = outputAffineMv[2];
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        neighClean = cs.isClean(neibPU->Y().pos(), ChannelType::LUMA);

        affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = neighClean && outputAffineMvSolid[2];
        affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand]  = outputAffineMvType[2];
        affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand]   = outputAffineMvPos[2];
      }
#endif
    }
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
    if (!checkLastAffineAMVPCandRedundancy(pu, affiAMVPInfo))
    {
      continue;
    }
#endif
    affiAMVPInfo.numCand++;

#if GPM_EXTENSION || (AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP)
    aiNeibeInherited[dir] = 1;
#endif
    return true;
  }

  return false;
}

#if GDR_ENABLED
void PU::xInheritedAffineMv(const PredictionUnit &pu, const PredictionUnit* puNeighbour, RefPicList eRefPicList, Mv rcMv[3], bool rcMvSolid[3], MvpType rcMvType[3], Position rcMvPos[3])
{
  const CodingStructure &cs = *pu.cs;
  const bool             isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));

  int posNeiX = puNeighbour->Y().pos().x;
  int posNeiY = puNeighbour->Y().pos().y;
  int posCurX = pu.Y().pos().x;
  int posCurY = pu.Y().pos().y;

  int neiW = puNeighbour->Y().width;
  int curW = pu.Y().width;
  int neiH = puNeighbour->Y().height;
  int curH = pu.Y().height;

  Mv mvLT, mvRT, mvLB;

  mvLT = puNeighbour->mvAffi[eRefPicList][0];
  mvRT = puNeighbour->mvAffi[eRefPicList][1];
  mvLB = puNeighbour->mvAffi[eRefPicList][2];


#if GDR_ENABLED
  bool neighClean = true;

  if (isEncodeGdrClean)
  {
    neighClean = cs.isClean(puNeighbour->Y().pos(), ChannelType::LUMA);

    rcMvSolid[0] = neighClean;
    rcMvSolid[1] = neighClean;
    rcMvSolid[2] = neighClean;

    rcMvType[0] = AFFINE_INHERIT;
    rcMvType[1] = AFFINE_INHERIT;
    rcMvType[2] = AFFINE_INHERIT;

    rcMvPos[0] = puNeighbour->Y().pos();
    rcMvPos[1] = puNeighbour->Y().pos();
    rcMvPos[2] = puNeighbour->Y().pos();
  }
#endif


#if !AFFINE_RM_CONSTRAIN
  bool isTopCtuBoundary = false;
  if ((posNeiY + neiH) % pu.cs->sps->getCTUSize() == 0 && (posNeiY + neiH) == posCurY)
  {
    // use bottom-left and bottom-right sub-block MVs for inheritance
    const Position posRB = puNeighbour->Y().bottomRight();
    const Position posLB = puNeighbour->Y().bottomLeft();

    mvLT = puNeighbour->getMotionInfo(posLB).mv[eRefPicList];
    mvRT = puNeighbour->getMotionInfo(posRB).mv[eRefPicList];

#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      neighClean = cs.isClean(puNeighbour->Y().pos(), ChannelType::LUMA);

      rcMvSolid[0] = cs.isClean(posLB, ChannelType::LUMA);
      rcMvSolid[1] = cs.isClean(posRB, ChannelType::LUMA);
      rcMvSolid[2] = neighClean;

      rcMvType[0]  = AFFINE_INHERIT_LB_RB;
      rcMvType[1]  = AFFINE_INHERIT_LB_RB;
      rcMvType[2]  = AFFINE_INHERIT_LB_RB;

      rcMvPos[0]   = posLB;
      rcMvPos[1]   = posRB;
      rcMvPos[2]   = puNeighbour->Y().pos();
    }
#endif

    posNeiY += neiH;
    isTopCtuBoundary = true;
  }
#endif

  int shift = MAX_CU_DEPTH;
  int dmvHorX, dmvHorY, dmvVerX, dmvVerY;

  dmvHorX = (mvRT - mvLT).getHor() << (shift - floorLog2(neiW));
  dmvHorY = (mvRT - mvLT).getVer() << (shift - floorLog2(neiW));
#if AFFINE_RM_CONSTRAIN
  if (puNeighbour->cu->affineType == AffineModel::_6_PARAMS)
#else
  if (puNeighbour->cu->affineType == AffineModel::_6_PARAMS && !isTopCtuBoundary)
#endif
  {
    dmvVerX = (mvLB - mvLT).getHor() << (shift - floorLog2(neiH));
    dmvVerY = (mvLB - mvLT).getVer() << (shift - floorLog2(neiH));
  }
  else
  {
    dmvVerX = -dmvHorY;
    dmvVerY = dmvHorX;
  }

  int mvScaleHor = mvLT.getHor() << shift;
  int mvScaleVer = mvLT.getVer() << shift;

  // v0
  rcMv[0].hor = mvScaleHor + dmvHorX * (posCurX - posNeiX) + dmvVerX * (posCurY - posNeiY);
  rcMv[0].ver = mvScaleVer + dmvHorY * (posCurX - posNeiX) + dmvVerY * (posCurY - posNeiY);
  rcMv[0] >>= shift;
  rcMv[0].clipToStorageBitDepth();

  // v1
  rcMv[1].hor = mvScaleHor + dmvHorX * (posCurX + curW - posNeiX) + dmvVerX * (posCurY - posNeiY);
  rcMv[1].ver = mvScaleVer + dmvHorY * (posCurX + curW - posNeiX) + dmvVerY * (posCurY - posNeiY);
  rcMv[1] >>= shift;
  rcMv[1].clipToStorageBitDepth();

  // v2
#if !AFFINE_MERGE_CAND_EXT
  if (pu.cu->affineType == AffineModel::_6_PARAMS)
#endif
  {
    rcMv[2].hor = mvScaleHor + dmvHorX * (posCurX - posNeiX) + dmvVerX * (posCurY + curH - posNeiY);
    rcMv[2].ver = mvScaleVer + dmvHorY * (posCurX - posNeiX) + dmvVerY * (posCurY + curH - posNeiY);
    rcMv[2] >>= shift;
    rcMv[2].clipToStorageBitDepth();
  }
}
#endif

void PU::xInheritedAffineMv( const PredictionUnit &pu, const PredictionUnit* puNeighbour, RefPicList eRefPicList, Mv rcMv[3] )
{
  int posNeiX = puNeighbour->Y().pos().x;
  int posNeiY = puNeighbour->Y().pos().y;
  int posCurX = pu.Y().pos().x;
  int posCurY = pu.Y().pos().y;

  int neiW = puNeighbour->Y().width;
  int curW = pu.Y().width;
  int neiH = puNeighbour->Y().height;
  int curH = pu.Y().height;

  Mv mvLT, mvRT, mvLB;
  mvLT = puNeighbour->mvAffi[eRefPicList][0];
  mvRT = puNeighbour->mvAffi[eRefPicList][1];
  mvLB = puNeighbour->mvAffi[eRefPicList][2];

#if !AFFINE_RM_CONSTRAIN
  bool isTopCtuBoundary = false;
  if ( (posNeiY + neiH) % pu.cs->sps->getCTUSize() == 0 && (posNeiY + neiH) == posCurY )
  {
    // use bottom-left and bottom-right sub-block MVs for inheritance
    const Position posRB = puNeighbour->Y().bottomRight();
    const Position posLB = puNeighbour->Y().bottomLeft();
    mvLT = puNeighbour->getMotionInfo( posLB ).mv[eRefPicList];
    mvRT = puNeighbour->getMotionInfo( posRB ).mv[eRefPicList];
    posNeiY += neiH;
    isTopCtuBoundary = true;
  }
#endif

  int shift = MAX_CU_DEPTH;
  int dmvHorX, dmvHorY, dmvVerX, dmvVerY;

  dmvHorX = (mvRT - mvLT).getHor() * (1 << (shift - floorLog2(neiW)));
  dmvHorY = (mvRT - mvLT).getVer() * (1 << (shift - floorLog2(neiW)));
#if AFFINE_RM_CONSTRAIN
  if (puNeighbour->cu->affineType == AffineModel::_6_PARAMS)
#else
  if (puNeighbour->cu->affineType == AffineModel::_6_PARAMS && !isTopCtuBoundary)
#endif
  {
    dmvVerX = (mvLB - mvLT).getHor() * (1 << (shift - floorLog2(neiH)));
    dmvVerY = (mvLB - mvLT).getVer() * (1 << (shift - floorLog2(neiH)));
  }
  else
  {
    dmvVerX = -dmvHorY;
    dmvVerY = dmvHorX;
  }

  int mvScaleHor = mvLT.getHor() * (1 << shift);
  int mvScaleVer = mvLT.getVer() * (1 << shift);

  // v0
  rcMv[0].hor = mvScaleHor + dmvHorX * (posCurX - posNeiX) + dmvVerX * (posCurY - posNeiY);
  rcMv[0].ver = mvScaleVer + dmvHorY * (posCurX - posNeiX) + dmvVerY * (posCurY - posNeiY);
  rcMv[0] >>= shift;
  rcMv[0].clipToStorageBitDepth();

  // v1
  rcMv[1].hor = mvScaleHor + dmvHorX * (posCurX + curW - posNeiX) + dmvVerX * (posCurY - posNeiY);
  rcMv[1].ver = mvScaleVer + dmvHorY * (posCurX + curW - posNeiX) + dmvVerY * (posCurY - posNeiY);
  rcMv[1] >>= shift;
  rcMv[1].clipToStorageBitDepth();

  // v2
#if !AFFINE_MERGE_CAND_EXT
  if (pu.cu->affineType == AffineModel::_6_PARAMS)
#endif
  {
    rcMv[2].hor = mvScaleHor + dmvHorX * (posCurX - posNeiX) + dmvVerX * (posCurY + curH - posNeiY);
    rcMv[2].ver = mvScaleVer + dmvHorY * (posCurX - posNeiX) + dmvVerY * (posCurY + curH - posNeiY);
    rcMv[2] >>= shift;
    rcMv[2].clipToStorageBitDepth();
  }
}


void PU::fillAffineMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx, AffineAMVPInfo &affiAMVPInfo)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  affiAMVPInfo.numCand = 0;

  if (refIdx < 0)
  {
    return;
  }

#if GDR_ENABLED
  const CodingStructure &cs = *pu.cs;
  const bool             isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool &allCandSolidInAbove = affiAMVPInfo.allCandSolidInAbove;

  if (isEncodeGdrClean)
  {
    allCandSolidInAbove = true;

    affiAMVPInfo.allCandSolidInAbove = true;
    for (int i = 0; i < AMVP_MAX_NUM_CANDS_MEM; i++)
    {
      affiAMVPInfo.mvSolidLT[i] = true;
      affiAMVPInfo.mvSolidRT[i] = true;
      affiAMVPInfo.mvSolidLB[i] = true;
    }
  }
#endif
  // insert inherited affine candidates
  Mv outputAffineMv[3];
#if GDR_ENABLED
  bool     outputAffineMvSolid[3];
  MvpType  outputAffineMvType[3];
  Position outputAffineMvPos[3];
#endif
  Position posLT = pu.Y().topLeft();
  Position posRT = pu.Y().topRight();
  Position posLB = pu.Y().bottomLeft();

#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
  int aiNeibeInherited[5];
  memset(aiNeibeInherited, 0, sizeof(aiNeibeInherited));
  Position neiPositions[5] = { posLB.offset(-2, -1), posRT.offset(-1, -2), posRT.offset(3, -2), posLB.offset(-2, 3),
                               posLT.offset(-2, -2) };
  const PredictionUnit* neiPU[5];
  for (int nei = 0; nei < 5; nei++)
  {
    neiPU[nei] = pu.cs->getPURestricted(neiPositions[nei], pu, pu.chType);
  }
  int neiIdx[5] = {
    0, 1, 2, 3, 4,
  };
  int leftNeiIdx[2];
  int leftAffNeiNum = 0;

  int aboveNeiIdx[3];
  int aboveAffNeiNum = 0;

  if (neiPU[3] && CU::isInter(*neiPU[3]->cu) && neiPU[3]->cu->affine && neiPU[3]->mergeType == MergeType::DEFAULT_N)
  {
    MotionInfo mvInfo = neiPU[3]->getMotionInfo(neiPositions[3]);
    if (mvInfo.isInter && mvInfo.interDir > 1 && mvInfo.interDir <= 3)
    {
      leftNeiIdx[leftAffNeiNum++] = 3;
    }
  }
  if (neiPU[0] && CU::isInter(*neiPU[0]->cu) && neiPU[0]->cu->affine && neiPU[0]->mergeType == MergeType::DEFAULT_N)
  {
    MotionInfo mvInfo = neiPU[0]->getMotionInfo(neiPositions[0]);
    if (mvInfo.isInter && mvInfo.interDir > 1 && mvInfo.interDir <= 3)
    {
      leftNeiIdx[leftAffNeiNum++] = 0;
    }
  }
  if (neiPU[2] && CU::isInter(*neiPU[2]->cu) && neiPU[2]->cu->affine && neiPU[2]->mergeType == MergeType::DEFAULT_N)
  {
    MotionInfo mvInfo = neiPU[2]->getMotionInfo(neiPositions[2]);
    if (mvInfo.isInter && mvInfo.interDir > 1 && mvInfo.interDir <= 3)
    {
      aboveNeiIdx[aboveAffNeiNum++] = 2;
    }
  }
  if (neiPU[1] && CU::isInter(*neiPU[1]->cu) && neiPU[1]->cu->affine && neiPU[1]->mergeType == MergeType::DEFAULT_N)
  {
    MotionInfo mvInfo = neiPU[1]->getMotionInfo(neiPositions[1]);
    if (mvInfo.isInter && mvInfo.interDir > 1 && mvInfo.interDir <= 3)
    {
      aboveNeiIdx[aboveAffNeiNum++] = 1;
    }
  }
  if (neiPU[4] && CU::isInter(*neiPU[4]->cu) && neiPU[4]->cu->affine && neiPU[4]->mergeType == MergeType::DEFAULT_N)
  {
    MotionInfo mvInfo = neiPU[4]->getMotionInfo(neiPositions[4]);
    if (mvInfo.isInter && mvInfo.interDir > 1 && mvInfo.interDir <= 3)
    {
      aboveNeiIdx[aboveAffNeiNum++] = 4;
    }
  }
  // check left neighbor
  if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, affiAMVPInfo, aiNeibeInherited))
  {
    addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_LEFT, affiAMVPInfo, aiNeibeInherited);
  }
  leftAffNeiNum = 0;

  // check above neighbor
  if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, affiAMVPInfo, aiNeibeInherited))
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE, affiAMVPInfo, aiNeibeInherited))
    {
      addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, affiAMVPInfo, aiNeibeInherited);
    }
  }
  aboveAffNeiNum = 0;

#if GPM_EXTENSION
  if (!aiNeibeInherited[MD_BELOW_LEFT] && !aiNeibeInherited[MD_LEFT])
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, affiAMVPInfo, aiNeibeInherited, true))
    {
      addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_LEFT, affiAMVPInfo, aiNeibeInherited, true);
    }
  }
  if (!aiNeibeInherited[MD_ABOVE_RIGHT] && !aiNeibeInherited[MD_ABOVE] && !aiNeibeInherited[MD_ABOVE_LEFT])
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, affiAMVPInfo, aiNeibeInherited, true))
    {
      if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE, affiAMVPInfo, aiNeibeInherited, true))
      {
        addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, affiAMVPInfo, aiNeibeInherited, true);
      }
    }
  }
#endif

  for (int affHMVPIdx = 0; affHMVPIdx < 1; affHMVPIdx++)
  {
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand < affiAMVPInfo.maxStorageSize && leftAffNeiNum > 0)
#else
    if (affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS && leftAffNeiNum > 0)
#endif
    {
#if JVET_Z0118_GDR
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo,
                                   (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, 0, leftNeiIdx,
                                   leftAffNeiNum, aiNeibeInherited, true);
#else
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, pu.cs->motionLut.lutAff, 0, leftNeiIdx,
                                   leftAffNeiNum, aiNeibeInherited, true);
#endif
    }
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand < affiAMVPInfo.maxStorageSize && aboveAffNeiNum > 0)
#else
    if (affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS && aboveAffNeiNum > 0)
#endif
    {
#if JVET_Z0118_GDR
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo,
                                   (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, 0, aboveNeiIdx,
                                   aboveAffNeiNum, aiNeibeInherited, true);
#else
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, pu.cs->motionLut.lutAff, 0, aboveNeiIdx,
                                   aboveAffNeiNum, aiNeibeInherited, true);
#endif
    }
  }
#else
#if GPM_EXTENSION
  int aiNeibeInherited[5] = { 0 };

  // check left neighbor
  if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, affiAMVPInfo, aiNeibeInherited))
  {
    addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_LEFT, affiAMVPInfo, aiNeibeInherited);
  }

  // check above neighbor
  if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, affiAMVPInfo, aiNeibeInherited))
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE, affiAMVPInfo, aiNeibeInherited))
    {
      addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, affiAMVPInfo, aiNeibeInherited);
    }
  }

  if (!aiNeibeInherited[MD_BELOW_LEFT] && !aiNeibeInherited[MD_LEFT])
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, affiAMVPInfo, aiNeibeInherited, true))
    {
      addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLB, MD_LEFT, affiAMVPInfo, aiNeibeInherited, true);
    }
  }
  if (!aiNeibeInherited[MD_ABOVE_RIGHT] && !aiNeibeInherited[MD_ABOVE] && !aiNeibeInherited[MD_ABOVE_LEFT])
  {
    if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, affiAMVPInfo, aiNeibeInherited, true))
    {
      if (!addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posRT, MD_ABOVE, affiAMVPInfo, aiNeibeInherited, true))
      {
        addAffineMVPCandUnscaled(pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, affiAMVPInfo, aiNeibeInherited, true);
      }
    }
  }
#else
  // check left neighbor
  if ( !addAffineMVPCandUnscaled( pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, affiAMVPInfo ) )
  {
    addAffineMVPCandUnscaled( pu, eRefPicList, refIdx, posLB, MD_LEFT, affiAMVPInfo );
  }

  // check above neighbor
  if ( !addAffineMVPCandUnscaled( pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, affiAMVPInfo ) )
  {
    if ( !addAffineMVPCandUnscaled( pu, eRefPicList, refIdx, posRT, MD_ABOVE, affiAMVPInfo ) )
    {
      addAffineMVPCandUnscaled( pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, affiAMVPInfo );
    }
  }
#endif
#endif
  if ( affiAMVPInfo.numCand >= AMVP_MAX_NUM_CANDS )
  {
    for (int i = 0; i < affiAMVPInfo.numCand; i++)
    {
      affiAMVPInfo.mvCandLT[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
      affiAMVPInfo.mvCandRT[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
      affiAMVPInfo.mvCandLB[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
    }
    return;
  }

  // insert constructed affine candidates
  int cornerMVPattern = 0;

  //-------------------  V0 (START) -------------------//
  AMVPInfo amvpInfo0;
  amvpInfo0.numCand = 0;

#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    amvpInfo0.allCandSolidInAbove = true;
    for (int i = 0; i < AMVP_MAX_NUM_CANDS_MEM; i++)
    {
      amvpInfo0.mvSolid[i] = true;
      amvpInfo0.mvValid[i] = true;
    }
  }
#endif

  // A->C: Above Left, Above, Left
  addMVPCandUnscaled( pu, eRefPicList, refIdx, posLT, MD_ABOVE_LEFT, amvpInfo0 );
  if ( amvpInfo0.numCand < 1 )
  {
    addMVPCandUnscaled( pu, eRefPicList, refIdx, posLT, MD_ABOVE, amvpInfo0 );
  }
  if ( amvpInfo0.numCand < 1 )
  {
    addMVPCandUnscaled( pu, eRefPicList, refIdx, posLT, MD_LEFT, amvpInfo0 );
  }
  cornerMVPattern = cornerMVPattern | amvpInfo0.numCand;

  //-------------------  V1 (START) -------------------//
  AMVPInfo amvpInfo1;
  amvpInfo1.numCand = 0;

#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    amvpInfo1.allCandSolidInAbove = true;
    for (int i = 0; i < AMVP_MAX_NUM_CANDS_MEM; i++)
    {
      amvpInfo1.mvSolid[i] = true;
      amvpInfo1.mvValid[i] = true;
    }
  }
#endif

  // D->E: Above, Above Right
  addMVPCandUnscaled( pu, eRefPicList, refIdx, posRT, MD_ABOVE, amvpInfo1 );
  if ( amvpInfo1.numCand < 1 )
  {
    addMVPCandUnscaled( pu, eRefPicList, refIdx, posRT, MD_ABOVE_RIGHT, amvpInfo1 );
  }
  cornerMVPattern = cornerMVPattern | (amvpInfo1.numCand << 1);

  //-------------------  V2 (START) -------------------//
  AMVPInfo amvpInfo2;
  amvpInfo2.numCand = 0;

#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    amvpInfo2.allCandSolidInAbove = true;
    for (int i = 0; i < AMVP_MAX_NUM_CANDS_MEM; i++)
    {
      amvpInfo2.mvSolid[i] = true;
      amvpInfo2.mvValid[i] = true;
    }
  }
#endif

  // F->G: Left, Below Left
  addMVPCandUnscaled( pu, eRefPicList, refIdx, posLB, MD_LEFT, amvpInfo2 );
  if ( amvpInfo2.numCand < 1 )
  {
    addMVPCandUnscaled( pu, eRefPicList, refIdx, posLB, MD_BELOW_LEFT, amvpInfo2 );
  }
  cornerMVPattern = cornerMVPattern | (amvpInfo2.numCand << 2);

  outputAffineMv[0] = amvpInfo0.mvCand[0];
  outputAffineMv[1] = amvpInfo1.mvCand[0];
  outputAffineMv[2] = amvpInfo2.mvCand[0];

#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    outputAffineMvSolid[0] = amvpInfo0.mvSolid[0] && allCandSolidInAbove;
    outputAffineMvSolid[1] = amvpInfo1.mvSolid[0] && allCandSolidInAbove;
    outputAffineMvSolid[2] = amvpInfo2.mvSolid[0] && allCandSolidInAbove;

    outputAffineMvPos[0] = amvpInfo0.mvPos[0];
    outputAffineMvPos[1] = amvpInfo1.mvPos[0];
    outputAffineMvPos[2] = amvpInfo2.mvPos[0];

    outputAffineMvType[0] = amvpInfo0.mvType[0];
    outputAffineMvType[1] = amvpInfo1.mvType[0];
    outputAffineMvType[2] = amvpInfo2.mvType[0];

    allCandSolidInAbove = allCandSolidInAbove && outputAffineMvSolid[0] && outputAffineMvSolid[1] && outputAffineMvSolid[2];
  }
#endif
  outputAffineMv[0].roundAffinePrecInternal2Amvr(pu.cu->imv);
  outputAffineMv[1].roundAffinePrecInternal2Amvr(pu.cu->imv);
  outputAffineMv[2].roundAffinePrecInternal2Amvr(pu.cu->imv);

  if (cornerMVPattern == 7 || (cornerMVPattern == 3 && pu.cu->affineType == AffineModel::_4_PARAMS))
  {
    affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand] = outputAffineMv[0];
    affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand] = outputAffineMv[1];
    affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand] = outputAffineMv[2];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = outputAffineMvSolid[0] && allCandSolidInAbove;
      affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = outputAffineMvSolid[1] && allCandSolidInAbove;
      affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = outputAffineMvSolid[2] && allCandSolidInAbove;

      affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand] = outputAffineMvPos[0];
      affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand] = outputAffineMvPos[1];
      affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand] = outputAffineMvPos[2];

      affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand] = outputAffineMvType[0];
      affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand] = outputAffineMvType[1];
      affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand] = outputAffineMvType[2];

      allCandSolidInAbove = allCandSolidInAbove && outputAffineMvSolid[0] && outputAffineMvSolid[1] && outputAffineMvSolid[2];
    }
#endif
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
    if (checkLastAffineAMVPCandRedundancy(pu, affiAMVPInfo))
#endif
    affiAMVPInfo.numCand++;
  }
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
  for (int affHMVPIdx = 1; affHMVPIdx < MAX_NUM_AFF_HMVP_CANDS; affHMVPIdx++)
  {
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand < affiAMVPInfo.maxStorageSize && leftAffNeiNum > 0)
#else
    if (affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS && leftAffNeiNum > 0)
#endif
    {
#if JVET_Z0118_GDR
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo,
                                   (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, 0, leftNeiIdx,
                                   leftAffNeiNum, aiNeibeInherited, true);
#else
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, pu.cs->motionLut.lutAff, 0, leftNeiIdx,
                                   leftAffNeiNum, aiNeibeInherited, true);
#endif
    }
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand < affiAMVPInfo.maxStorageSize && aboveAffNeiNum > 0)
#else
    if (affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS && aboveAffNeiNum > 0)
#endif
    {
#if JVET_Z0118_GDR
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo,
                                   (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, 0, aboveNeiIdx,
                                   aboveAffNeiNum, aiNeibeInherited, true);
#else
      addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, pu.cs->motionLut.lutAff, 0, aboveNeiIdx,
                                   aboveAffNeiNum, aiNeibeInherited, true);
#endif
    }
  }
#endif
  if ( affiAMVPInfo.numCand < 2 )
  {
    // check corner MVs
    for ( int i = 2; i >= 0 && affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS; i-- )
    {
      if ( cornerMVPattern & (1 << i) ) // MV i exist
      {
        affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand] = outputAffineMv[i];
        affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand] = outputAffineMv[i];
        affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand] = outputAffineMv[i];
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = outputAffineMvSolid[i] && allCandSolidInAbove;
          affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = outputAffineMvSolid[i] && allCandSolidInAbove;
          affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = outputAffineMvSolid[i] && allCandSolidInAbove;

          affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand] = outputAffineMvPos[i];
          affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand] = outputAffineMvPos[i];
          affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand] = outputAffineMvPos[i];

          affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand] = outputAffineMvType[i];
          affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand] = outputAffineMvType[i];
          affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand] = outputAffineMvType[i];

          allCandSolidInAbove = allCandSolidInAbove && outputAffineMvSolid[i];
        }
#endif
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
        if (checkLastAffineAMVPCandRedundancy(pu, affiAMVPInfo))
#endif
        affiAMVPInfo.numCand++;
      }
    }

    // Get Temporal Motion Predictor
    if ( affiAMVPInfo.numCand < 2 && pu.cs->picHeader->getEnableTMVPFlag() )
    {
      const int refIdxCol = refIdx;

      Position posRB = pu.Y().bottomRight().offset( -3, -3 );

      const PreCalcValues& pcv = *pu.cs->pcv;

      Position posC0;
      bool C0Avail = false;
      Position posC1 = pu.Y().center();
      Mv cColMv;
      bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
      const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
      if (curSubPic.getTreatedAsPicFlag())
      {
        boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
          (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
      }
      if (boundaryCond)
      {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
        int posYInCtu = posRB.y & pcv.maxCUHeightMask;
        if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
        {
          posC0 = posRB.offset(4, 4);
          C0Avail = true;
        }
      }
#if JVET_Y0134_TMVP_REFPIC
      int colRefIdx = refIdxCol;
#endif
      if ( ( C0Avail && getColocatedMVP( pu, eRefPicList, posC0, cColMv
#if JVET_Y0134_TMVP_REFPIC
          , colRefIdx
#else
          , refIdxCol
#endif
          , false
#if JVET_Y0134_TMVP_REFPIC
          , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          ) ) || getColocatedMVP( pu, eRefPicList, posC1, cColMv
#if JVET_Y0134_TMVP_REFPIC
              , colRefIdx
#else
              , refIdxCol
#endif
              , false
#if JVET_Y0134_TMVP_REFPIC
              , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif

              ) )
      {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif
        cColMv.roundAffinePrecInternal2Amvr(pu.cu->imv);
        affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand] = cColMv;
        affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand] = cColMv;
        affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand] = cColMv;
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
#if JVET_Y0134_TMVP_REFPIC
          colRefIdx = refIdxCol;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
          Mv ccMv;

          bool posC0inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
          bool posC1inCurPicSolid = cs.isClean(posC1, ChannelType::LUMA);
          bool posC0inRefPicSolid = cs.isClean(posC0, eRefPicList, refIdxCol);
          bool posC1inRefPicSolid = cs.isClean(posC1, eRefPicList, refIdxCol);

          bool isMVP0exist = C0Avail && getColocatedMVP(pu, eRefPicList, posC0, ccMv
#if JVET_Y0134_TMVP_REFPIC
              , colRefIdx
#else
              , refIdxCol
#endif
              , false
#if JVET_Y0134_TMVP_REFPIC
              , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif
              );
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
          {
            int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
            refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
              , ccMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
              &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
              refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
          }
#endif
          if (isMVP0exist)
          {
            affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = posC0inCurPicSolid && posC0inRefPicSolid && allCandSolidInAbove;
            affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = posC0inCurPicSolid && posC0inRefPicSolid && allCandSolidInAbove;
            affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = posC0inCurPicSolid && posC0inRefPicSolid && allCandSolidInAbove;

            affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand] = posC0;
            affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand] = posC0;
            affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand] = posC0;

            affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand] = MVP_TMVP_C0;
            affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand] = MVP_TMVP_C0;
            affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand] = MVP_TMVP_C0;

            allCandSolidInAbove = allCandSolidInAbove && affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand];
          }
          else
          {
            affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = posC1inCurPicSolid && posC1inRefPicSolid && allCandSolidInAbove;
            affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = posC1inCurPicSolid && posC1inRefPicSolid && allCandSolidInAbove;
            affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = posC1inCurPicSolid && posC1inRefPicSolid && allCandSolidInAbove;

            affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand] = posC1;
            affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand] = posC1;
            affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand] = posC1;

            affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand] = MVP_TMVP_C1;
            affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand] = MVP_TMVP_C1;
            affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand] = MVP_TMVP_C1;

            allCandSolidInAbove = allCandSolidInAbove && affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand];
          }
        }
#endif
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
        if (checkLastAffineAMVPCandRedundancy(pu, affiAMVPInfo))
#endif
        affiAMVPInfo.numCand++;
      }
    }
#if AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand < affiAMVPInfo.maxStorageSize)
#else
    if (affiAMVPInfo.numCand < AMVP_MAX_NUM_CANDS)
#endif
    {
      for (int affHMVPIdx = 0; affHMVPIdx < MAX_NUM_AFF_HMVP_CANDS; affHMVPIdx++)
      {
#if JVET_Z0118_GDR
        addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, affHMVPIdx, neiIdx, 5, aiNeibeInherited, false);
#else
        addSpatialAffineAMVPHMVPCand(pu, eRefPicList, refIdx, affiAMVPInfo, pu.cs->motionLut.lutAff, affHMVPIdx, neiIdx, 5, aiNeibeInherited, false);
#endif
      }
    }
#endif
    if ( affiAMVPInfo.numCand < 2 )
    {
      // add zero MV
      for ( int i = affiAMVPInfo.numCand; i < AMVP_MAX_NUM_CANDS; i++ )
      {
        affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand].setZero();
        affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand].setZero();
        affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand].setZero();
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] = true && allCandSolidInAbove;
          affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] = true && allCandSolidInAbove;
          affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand] = true && allCandSolidInAbove;

          affiAMVPInfo.mvPosLT[affiAMVPInfo.numCand] = Position(0, 0);
          affiAMVPInfo.mvPosRT[affiAMVPInfo.numCand] = Position(0, 0);
          affiAMVPInfo.mvPosLB[affiAMVPInfo.numCand] = Position(0, 0);

          affiAMVPInfo.mvTypeLT[affiAMVPInfo.numCand] = MVP_ZERO;
          affiAMVPInfo.mvTypeRT[affiAMVPInfo.numCand] = MVP_ZERO;
          affiAMVPInfo.mvTypeLB[affiAMVPInfo.numCand] = MVP_ZERO;

          allCandSolidInAbove = allCandSolidInAbove && affiAMVPInfo.mvSolidLT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidRT[affiAMVPInfo.numCand] && affiAMVPInfo.mvSolidLB[affiAMVPInfo.numCand];
        }
#endif
        affiAMVPInfo.numCand++;
      }
    }
  }

  for (int i = 0; i < affiAMVPInfo.numCand; i++)
  {
    affiAMVPInfo.mvCandLT[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
    affiAMVPInfo.mvCandRT[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
    affiAMVPInfo.mvCandLB[i].roundAffinePrecInternal2Amvr(pu.cu->imv);
  }
}

bool PU::addMVPCandUnscaled(const PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx,
                            const Position &pos, const MvpDir &eDir, AMVPInfo &info)
{
  CodingStructure &cs = *pu.cs;

  const PredictionUnit *neibPU = nullptr;
  Position              neibPos;

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool &allCandSolidInAbove = info.allCandSolidInAbove;
#endif

  switch (eDir)
  {
  case MD_LEFT:
    neibPos = pos.offset( -1,  0 );
    break;
  case MD_ABOVE:
    neibPos = pos.offset(  0, -1 );
    break;
  case MD_ABOVE_RIGHT:
    neibPos = pos.offset(  1, -1 );
    break;
  case MD_BELOW_LEFT:
    neibPos = pos.offset( -1,  1 );
    break;
  case MD_ABOVE_LEFT:
    neibPos = pos.offset( -1, -1 );
    break;
  default:
    break;
  }

  neibPU = cs.getPURestricted( neibPos, pu, pu.chType );

  if (neibPU == nullptr || !CU::isInter(*neibPU->cu)
#if GPM_EXTENSION
    || !neibPU->getMotionInfo(neibPos).isInter
#endif
    )
  {
    return false;
  }

  const MotionInfo& neibMi        = neibPU->getMotionInfo( neibPos );

  const int        currRefPOC     = cs.slice->getRefPic(eRefPicList, refIdx)->getPOC();
  const RefPicList eRefPicList2nd = ( eRefPicList == REF_PIC_LIST_0 ) ? REF_PIC_LIST_1 : REF_PIC_LIST_0;

  for( int predictorSource = 0; predictorSource < 2; predictorSource++ ) // examine the indicated reference picture list, then if not available, examine the other list.
  {
    const RefPicList eRefPicListIndex = ( predictorSource == 0 ) ? eRefPicList : eRefPicList2nd;
    const int        neibRefIdx       = neibMi.refIdx[eRefPicListIndex];

    if( neibRefIdx >= 0 && currRefPOC == cs.slice->getRefPOC( eRefPicListIndex, neibRefIdx ) )
    {
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        bool isSolid = cs.isClean(neibPos, ChannelType::LUMA);

        info.mvSolid[info.numCand] = isSolid && allCandSolidInAbove;
        info.mvType[info.numCand] = (MvpType)eDir;
        info.mvPos[info.numCand] = neibPos;

        allCandSolidInAbove = isSolid && allCandSolidInAbove;
      }
#endif
      info.mvCand[info.numCand++] = neibMi.mv[eRefPicListIndex];
      return true;
    }
  }

  return false;
}

void PU::addAMVPHMVPCand(const PredictionUnit &pu, const RefPicList eRefPicList, const Picture* currRefPic, AMVPInfo &info)
{
  const Slice &slice = *(*pu.cs).slice;

  MotionInfo neibMi;
#if IBC_ARMC_TM
  auto &lut = pu.cs->motionLut.lut;
#else
  auto &lut = CU::isIBC(*pu.cu) ? pu.cs->motionLut.lutIbc : pu.cs->motionLut.lut;
#endif
  int              numAvailCandInLut = (int) lut.size();
  int              numAllowedCand    = std::min(MAX_NUM_HMVP_AVMPCANDS, numAvailCandInLut);
  const RefPicList eRefPicList2nd = (eRefPicList == REF_PIC_LIST_0) ? REF_PIC_LIST_1 : REF_PIC_LIST_0;

#if GDR_ENABLED
  CodingStructure &cs = *pu.cs;
  const bool       isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool &allCandSolidInAbove = info.allCandSolidInAbove;
#endif

#if GDR_ENABLED
  bool vbOnCtuBoundary = true;
  if (isEncodeGdrClean)
  {
    vbOnCtuBoundary = (pu.cs->picture->gdrParam.verBoundary == -1) || (pu.cs->picture->gdrParam.verBoundary % pu.cs->sps->getMaxCUWidth() == 0);
    allCandSolidInAbove = allCandSolidInAbove && vbOnCtuBoundary;
  }
#endif

  for (int mrgIdx = 1; mrgIdx <= numAllowedCand; mrgIdx++)
  {
    if (info.numCand >= AMVP_MAX_NUM_CANDS)
    {
      return;
    }
    neibMi = lut[mrgIdx - 1];

    for (int predictorSource = 0; predictorSource < 2; predictorSource++)
    {
      const RefPicList eRefPicListIndex = (predictorSource == 0) ? eRefPicList : eRefPicList2nd;
      const int        neibRefIdx = neibMi.refIdx[eRefPicListIndex];

#if IBC_ARMC_TM
      if (neibRefIdx >= 0 && (currRefPic == slice.getRefPic(eRefPicListIndex, neibRefIdx)))
#else
      if (neibRefIdx >= 0 && (CU::isIBC(*pu.cu) || (currRefPic == slice.getRefPic(eRefPicListIndex, neibRefIdx))))
#endif
      {
        Mv pmv = neibMi.mv[eRefPicListIndex];
        pmv.roundTransPrecInternal2Amvr(pu.cu->imv);

#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          info.mvPos[info.numCand]   = neibMi.sourcePos;
          info.mvType[info.numCand]  = MVP_HMVP;
          info.mvSolid[info.numCand] =
            allCandSolidInAbove && vbOnCtuBoundary;   //  cs.isClean(neibMi.soPos,ChannelType::LUMA);
          allCandSolidInAbove = allCandSolidInAbove && vbOnCtuBoundary;
        }
#endif
        info.mvCand[info.numCand++] = pmv;
        if (info.numCand >= AMVP_MAX_NUM_CANDS)
        {
          return;
        }
      }
    }
  }
}

bool PU::isBipredRestriction(const PredictionUnit &pu)
{
#if !INTER_RM_SIZE_CONSTRAINTS
  if(pu.cu->lumaSize().width == 4 && pu.cu->lumaSize().height ==4 )
  {
    return true;
  }
  /* disable bi-prediction for 4x8/8x4 */
  if ( pu.cu->lumaSize().width + pu.cu->lumaSize().height == 12 )
  {
    return true;
  }
#endif
  return false;
}

#if GDR_ENABLED
#if AFFINE_MERGE_CAND_EXT
bool PU::getAffineControlPointCand(const PredictionUnit &pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgType, bool isEncodeGdrClean, bool modelSolid[6])
#else
void PU::getAffineControlPointCand(const PredictionUnit &pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgType, bool isEncodeGdrClean, bool modelSolid[6])
#endif
#else
#if AFFINE_MERGE_CAND_EXT
bool PU::getAffineControlPointCand(const PredictionUnit &pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgType)
#else
void PU::getAffineControlPointCand(const PredictionUnit& pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgType)
#endif
#endif
{
  int cuW = pu.Y().width;
  int cuH = pu.Y().height;
  int vx, vy;
  int shift = MAX_CU_DEPTH;
  int shiftHtoW = shift + floorLog2(cuW) - floorLog2(cuH);

  // motion info
  Mv cMv[2][4];
#if AFFINE_MERGE_CAND_EXT
  int8_t refIdx[2] = { -1, -1 };
#else
  int refIdx[2] = { -1, -1 };
#endif
  int dir = 0;
  AffineModel curType   = (verNum == 2) ? AffineModel::_4_PARAMS : AffineModel::_6_PARAMS;
#if INTER_LIC
  bool licFlag = false;
#endif
  if ( verNum == 2 )
  {
    int idx0 = verIdx[0], idx1 = verIdx[1];
    if ( !isAvailable[idx0] || !isAvailable[idx1] )
    {
#if AFFINE_MERGE_CAND_EXT
      return false;
#else
      return;
#endif
    }

    for ( int l = 0; l < 2; l++ )
    {
      if ( mi[idx0].refIdx[l] >= 0 && mi[idx1].refIdx[l] >= 0 )
      {
        // check same refidx and different mv
        if ( mi[idx0].refIdx[l] == mi[idx1].refIdx[l])
        {
          dir |= (l + 1);
          refIdx[l] = mi[idx0].refIdx[l];
        }
      }
    }
#if INTER_LIC
    licFlag = mi[idx0].usesLIC || mi[idx1].usesLIC;
#endif
  }
  else if ( verNum == 3 )
  {
    int idx0 = verIdx[0], idx1 = verIdx[1], idx2 = verIdx[2];
    if ( !isAvailable[idx0] || !isAvailable[idx1] || !isAvailable[idx2] )
    {
#if AFFINE_MERGE_CAND_EXT
      return false;
#else
      return;
#endif
    }

    for ( int l = 0; l < 2; l++ )
    {
      if ( mi[idx0].refIdx[l] >= 0 && mi[idx1].refIdx[l] >= 0 && mi[idx2].refIdx[l] >= 0 )
      {
        // check same refidx and different mv
        if ( mi[idx0].refIdx[l] == mi[idx1].refIdx[l] && mi[idx0].refIdx[l] == mi[idx2].refIdx[l])
        {
          dir |= (l + 1);
          refIdx[l] = mi[idx0].refIdx[l];
        }
      }
    }
#if INTER_LIC
    licFlag = mi[idx0].usesLIC || mi[idx1].usesLIC || mi[idx2].usesLIC;
#endif
  }

  if ( dir == 0 )
  {
#if AFFINE_MERGE_CAND_EXT
    return false;
#else
    return;
#endif
  }

  for ( int l = 0; l < 2; l++ )
  {
    if ( dir & (l + 1) )
    {
      for ( int i = 0; i < verNum; i++ )
      {
        cMv[l][verIdx[i]] = mi[verIdx[i]].mv[l];
      }

      // convert to LT, RT[, [LB]]
      switch ( modelIdx )
      {
      case 0: // 0 : LT, RT, LB
        break;

      case 1: // 1 : LT, RT, RB
        cMv[l][2].hor = cMv[l][3].hor + cMv[l][0].hor - cMv[l][1].hor;
        cMv[l][2].ver = cMv[l][3].ver + cMv[l][0].ver - cMv[l][1].ver;
        cMv[l][2].clipToStorageBitDepth();
        break;

      case 2: // 2 : LT, LB, RB
        cMv[l][1].hor = cMv[l][3].hor + cMv[l][0].hor - cMv[l][2].hor;
        cMv[l][1].ver = cMv[l][3].ver + cMv[l][0].ver - cMv[l][2].ver;
        cMv[l][1].clipToStorageBitDepth();
        break;

      case 3: // 3 : RT, LB, RB
        cMv[l][0].hor = cMv[l][1].hor + cMv[l][2].hor - cMv[l][3].hor;
        cMv[l][0].ver = cMv[l][1].ver + cMv[l][2].ver - cMv[l][3].ver;
        cMv[l][0].clipToStorageBitDepth();
        break;

      case 4: // 4 : LT, RT
#if AFFINE_MERGE_CAND_EXT
      {
        Mv mvLT, mvRT, mvLB;
        mvLT = cMv[l][0];
        mvRT = cMv[l][1];
        int shift = MAX_CU_DEPTH;
        int iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;

        iDMvHorX = (mvRT - mvLT).getHor() << (shift - floorLog2(pu.lwidth()));
        iDMvHorY = (mvRT - mvLT).getVer() << (shift - floorLog2(pu.lwidth()));
        iDMvVerX = -iDMvHorY;
        iDMvVerY = iDMvHorX;

        int iMvScaleHor = mvLT.getHor() << shift;
        int iMvScaleVer = mvLT.getVer() << shift;
        int horTmp, verTmp;

        horTmp = iMvScaleHor + iDMvVerX * pu.lheight();
        verTmp = iMvScaleVer + iDMvVerY * pu.lheight();

        cMv[l][2].hor = horTmp;
        cMv[l][2].ver = verTmp;
        cMv[l][2] >>= shift;
        cMv[l][2].clipToStorageBitDepth();
      }
#endif
        break;

      case 5: // 5 : LT, LB
        vx = (cMv[l][0].hor * (1 << shift)) + ((cMv[l][2].ver - cMv[l][0].ver) * (1 << shiftHtoW));
        vy = (cMv[l][0].ver * (1 << shift)) - ((cMv[l][2].hor - cMv[l][0].hor) * (1 << shiftHtoW));
        cMv[l][1].set( vx, vy );
        cMv[l][1] >>= shift;
        cMv[l][1].clipToStorageBitDepth();
        break;

      default: THROW("Invalid model index!"); break;
      }
    }
    else
    {
      for ( int i = 0; i < 4; i++ )
      {
        cMv[l][i].hor = 0;
        cMv[l][i].ver = 0;
      }
    }
  }

#if AFFINE_MERGE_CAND_EXT
  Mv affMv[2][3] = { {cMv[0][1], cMv[0][2], cMv[0][3]}, {cMv[1][1], cMv[1][2], cMv[1][3]} };
  if (xCPMVSimCheck(pu, affMrgType, affMv, dir, refIdx, curType, (dir == 3) ? bcwIdx : BCW_DEFAULT))
  {
#if AFFINE_MERGE_CAND_EXT
    return false;
#else
    return;
#endif
  }
#endif
  for ( int i = 0; i < 3; i++ )
  {
    affMrgType.mvFieldNeighbours[affMrgType.numValidMergeCand][i][0].mv     = cMv[0][i];
    affMrgType.mvFieldNeighbours[affMrgType.numValidMergeCand][i][0].refIdx = refIdx[0];

    affMrgType.mvFieldNeighbours[affMrgType.numValidMergeCand][i][1].mv     = cMv[1][i];
    affMrgType.mvFieldNeighbours[affMrgType.numValidMergeCand][i][1].refIdx = refIdx[1];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      affMrgType.mvSolid[affMrgType.numValidMergeCand][i][0] = modelSolid[modelIdx];
      affMrgType.mvSolid[affMrgType.numValidMergeCand][i][1] = modelSolid[modelIdx];
    }
#endif
  }
  affMrgType.interDirNeighbours[affMrgType.numValidMergeCand] = dir;
  affMrgType.affineType[affMrgType.numValidMergeCand]         = curType;
  affMrgType.bcwIdx[affMrgType.numValidMergeCand]             = (dir == 3) ? bcwIdx : BCW_DEFAULT;
#if INTER_LIC
  affMrgType.licFlags[affMrgType.numValidMergeCand] = licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
  affMrgType.setDefaultLICParamToCtx(affMrgType.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
  affMrgType.obmcFlags[affMrgType.numValidMergeCand] = true;
#endif
#if AFFINE_MERGE_CAND_EXT
  return true;
#else
  affMrgType.numValidMergeCand++;
  return; 
#endif
}

#if CMVP
void PU::deriveChainedMVForAff(const PredictionUnit &pu, int list, MvField mvField, const MotionInfo miCascaded, int& interDir, int8_t* chainedRefIdx, Mv* chainedMv)
{
  const Slice &          slice = *pu.cs->slice;
  const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

  const Slice *pColSlice = nullptr;
  for (const auto s : pColPic->slices)
  {
    if (s->getIndependentSliceIdx() == miCascaded.sliceIdx)
    {
      pColSlice = s;
      break;
    }
  }
  CHECK(pColSlice == nullptr, "Slice segment not found");

  for (int colList = 0; colList < 2; colList++)
  {
    if (miCascaded.interDir&(1 << colList))
    {
      const int* chainedRefIdxList = slice.getChainedRefIdx(RefPicList(list), mvField.refIdx, RefPicList(colList), miCascaded.refIdx[colList]);
      int curList = -1;
      int8_t curRefIdx = -1;
      if (miCascaded.isIBCmot)
      {
        if (chainedRefIdx[list] < 0)
        {
          curList = list;
          curRefIdx = mvField.refIdx;
        }
        else // BiPredictive IBC
        {
          int l = 1 - list;
          curList = l;
          curRefIdx = chainedRefIdxList[l];
        }
      }
      else
      {
        for (int l = 0; l < (slice.isInterB() ? 2 : 1) && curRefIdx < 0; l++)
        {
          if (interDir&(1 << l))
          {
            continue;
          }
          curList = l;
          curRefIdx = chainedRefIdxList[l];
        }
      }
      if (curRefIdx >= 0)
      {
        CHECK(interDir&(1 << curList), "Already use list");
        interDir |= 1 << curList;
        chainedRefIdx[curList] = curRefIdx;
        chainedMv[curList] = mvField.mv + miCascaded.mv[colList];
        if (!slice.isInterB())
        {
          break;
        }
      }
    }
  }
  return;
}
#if AFFINE_MERGE_CAND_EXT && CMVP
void PU::getChainedNonAdjCstMergeCand(const PredictionUnit &pu, AffineMergeCtx &affMrgCtx, int list, const int mrgCandIdx)
{
  const CodingStructure &cs = *pu.cs;
  const Slice &          slice = *pu.cs->slice;
  const uint32_t maxNumAffineMergeCand = slice.getPicHeader()->getMaxNumAffineMergeCand();
  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask = ~(scale - 1);


  const SubPic &curSubPic = pu.cs->pps->getSubPicFromPos(pu.lumaPos());

  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const Position posLT[3] = { pu.Y().topLeft().offset(-1, -1), pu.Y().topLeft().offset(0, -1), pu.Y().topLeft().offset(-1, 0) };
  const Position posRT[2] = { pu.Y().topRight().offset(0, -1), pu.Y().topRight().offset(1, -1) };
  const Position posLB[2] = { pu.Y().bottomLeft().offset(-1, 0), pu.Y().bottomLeft().offset(-1, 1) };

  for (int i = 1; i < (AFF_NON_ADJACENT_DIST + 1); i++)
  {
    MotionInfo miNew[4];
    Position   posNew[4];
    bool       isAvailableNew[4] = { false, false, false, false };
    int8_t     neighBcwNew[2] = { BCW_DEFAULT, BCW_DEFAULT };

    const Position        posTRNew = Position(posRT[0].x, posRT[0].y - (i * ((int)pu.Y().height)));
    const PredictionUnit *puNeighTRNew = cs.getPURestricted(posTRNew, pu, pu.chType);
#if GPM_EXTENSION
    if (puNeighTRNew && CU::isInter(*puNeighTRNew->cu) && puNeighTRNew->getMotionInfo(posTRNew).isInter && PU::isDiffMER(pu.lumaPos(), posTRNew, plevel))
#else
    if (puNeighTRNew && CU::isInter(*puNeighTRNew->cu) && PU::isDiffMER(pu.lumaPos(), posTRNew, plevel))
#endif
    {
      if (puNeighTRNew->getMotionInfo(posTRNew).refIdx[list] < 0)
      {
        continue;
      }

      MvField mvField = MvField(puNeighTRNew->getMotionInfo(posTRNew).mv[list], puNeighTRNew->getMotionInfo(posTRNew).refIdx[list]);
      Mv cMv = mvField.mv;
      cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

      if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        continue;
      }

      Position posCand(posTRNew.x + cMv.getHor(), posTRNew.y + cMv.getVer());

      posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
      posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
      posCand.x = posCand.x & mask;
      posCand.y = posCand.y & mask;

      if (!curSubPic.getTreatedAsPicFlag() || curSubPic.isContainingPos(posCand))
      {
        const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);

#if JVET_AA0070_RRIBC
        if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
        if (!miCascaded.isInter)
#endif
        {
          int interDir = 0;
          int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
          Mv chainedMv[NUM_REF_PIC_LIST_01];
          chainedMv[REF_PIC_LIST_0].setZero();
          chainedMv[REF_PIC_LIST_1].setZero();

          deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);

          if (interDir != 0)
          {
            isAvailableNew[1] = true;
            miNew[1] = miCascaded;
            miNew[1].mv[0] = chainedMv[0];
            miNew[1].mv[1] = chainedMv[1];
            miNew[1].refIdx[0] = chainedRefIdx[0];
            miNew[1].refIdx[1] = chainedRefIdx[1];
            miNew[1].interDir = interDir;
            neighBcwNew[1] = BCW_DEFAULT;

            posNew[1] = posTRNew;
            CHECK(posTRNew.x < 0 || posTRNew.y < 0, "posTRNew < 0");
          }
        }
      }
    }

    for (int j = 1; j < (AFF_NON_ADJACENT_DIST + 1); j++)
    {
      isAvailableNew[0] = false;
      isAvailableNew[2] = false;
      const Position        posLBNew = Position(posLB[0].x - (j * ((int)pu.Y().width)), posLB[0].y);
      const PredictionUnit *puNeighLBNew = cs.getPURestricted(posLBNew, pu, pu.chType);
#if GPM_EXTENSION
      if (puNeighLBNew && CU::isInter(*puNeighLBNew->cu) && puNeighLBNew->getMotionInfo(posLBNew).isInter && PU::isDiffMER(pu.lumaPos(), posLBNew, plevel))
#else
      if (puNeighLBNew && CU::isInter(*puNeighLBNew->cu) && PU::isDiffMER(pu.lumaPos(), posLBNew, plevel))
#endif
      {
        if (puNeighLBNew->getMotionInfo(posLBNew).refIdx[list] < 0)
        {
          continue;
        }

        MvField mvField = MvField(puNeighLBNew->getMotionInfo(posLBNew).mv[list], puNeighLBNew->getMotionInfo(posLBNew).refIdx[list]);
        Mv cMv = mvField.mv;
        cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

        if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
        {
          continue;
        }

        Position posCand(posLBNew.x + cMv.getHor(), posLBNew.y + cMv.getVer());

        posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
        posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
        posCand.x = posCand.x & mask;
        posCand.y = posCand.y & mask;

        if (!curSubPic.getTreatedAsPicFlag() || curSubPic.isContainingPos(posCand))
        {
          const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);

#if JVET_AA0070_RRIBC
          if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
          if (!miCascaded.isInter)
#endif
          {
            int interDir = 0;
            int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
            Mv chainedMv[NUM_REF_PIC_LIST_01];
            chainedMv[REF_PIC_LIST_0].setZero();
            chainedMv[REF_PIC_LIST_1].setZero();

            deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);

            if (interDir != 0)
            {
              isAvailableNew[2] = true;
              miNew[2] = miCascaded;
              miNew[2].mv[0] = chainedMv[0];
              miNew[2].mv[1] = chainedMv[1];
              miNew[2].refIdx[0] = chainedRefIdx[0];
              miNew[2].refIdx[1] = chainedRefIdx[1];
              miNew[2].interDir = interDir;

              posNew[2] = posLBNew;
              CHECK(posLBNew.x < 0 || posLBNew.y < 0, "posLBNew < 0");
            }
          }
        }
      }
      if (!isAvailableNew[1] && !isAvailableNew[2])
      {
        continue;
      }

      PosType posX = isAvailableNew[2] ? posNew[2].x : (posLT[0].x - (j * ((int)pu.Y().width)));
      PosType posY = isAvailableNew[1] ? posNew[1].y : (posLT[0].y - (i * ((int)pu.Y().height)));
      if (posX < 0)
      {
        posX = isAvailableNew[1] ? posLT[1].x : -1;
      }
      if (posY < 0)
      {
        posY = isAvailableNew[2] ? posLT[2].y : -1;
      }

      const Position        posLTNew = Position(posX, posY);
      const PredictionUnit *puNeighLTNew = cs.getPURestricted(posLTNew, pu, pu.chType);
#if GPM_EXTENSION
      if (puNeighLTNew && CU::isInter(*puNeighLTNew->cu) && puNeighLTNew->getMotionInfo(posLTNew).isInter && PU::isDiffMER(pu.lumaPos(), posLTNew, plevel))
#else
      if (puNeighLTNew && CU::isInter(*puNeighLTNew->cu) && PU::isDiffMER(pu.lumaPos(), posLTNew, plevel))
#endif
      {
        if (puNeighLTNew->getMotionInfo(posLTNew).refIdx[list] < 0)
        {
          continue;
        }

        MvField mvField = MvField(puNeighLTNew->getMotionInfo(posLTNew).mv[list], puNeighLTNew->getMotionInfo(posLTNew).refIdx[list]);
        Mv cMv = mvField.mv;
        cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

        if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
        {
          continue;
        }

        Position posCand(posLTNew.x + cMv.getHor(), posLTNew.y + cMv.getVer());

        posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
        posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
        posCand.x = posCand.x & mask;
        posCand.y = posCand.y & mask;

        if (!curSubPic.getTreatedAsPicFlag() || curSubPic.isContainingPos(posCand))
        {
          const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);

#if JVET_AA0070_RRIBC
          if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
          if (!miCascaded.isInter)
#endif
          {
            int interDir = 0;
            int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
            Mv chainedMv[NUM_REF_PIC_LIST_01];
            chainedMv[REF_PIC_LIST_0].setZero();
            chainedMv[REF_PIC_LIST_1].setZero();

            deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);

            if (interDir != 0)
            {
              isAvailableNew[0] = true;
              miNew[0] = miCascaded;
              miNew[0].mv[0] = chainedMv[0];
              miNew[0].mv[1] = chainedMv[1];
              miNew[0].refIdx[0] = chainedRefIdx[0];
              miNew[0].refIdx[1] = chainedRefIdx[1];
              miNew[0].interDir = interDir;
              neighBcwNew[0] = BCW_DEFAULT;

              posNew[0] = posLTNew;
              CHECK(posLTNew.x < 0 || posLTNew.y < 0, "posLTNew < 0");
            }
          }
        }
      }

      if (!addNonAdjAffineConstructedCPMV(pu, miNew, isAvailableNew, posNew, neighBcwNew[0], affMrgCtx, mrgCandIdx))
      {
        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
  }
}
#endif
void PU::getChainedCstMergeCand(const PredictionUnit &pu, AffineMergeCtx &affMrgCtx, int list, const int mrgCandIdx)
{
  MotionInfo mi[4];
  bool isAvailable[4] = { false };

  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;

  const Slice &slice = *pu.cs->slice;
  const uint32_t maxNumAffineMergeCand = slice.getPicHeader()->getMaxNumAffineMergeCand();

#if GDR_ENABLED
  const bool isEncodeGdrClean =
    pu.cs->sps->getGDREnabledFlag() && pu.cs->pcv->isEncoder
    && ((pu.cs->picture->gdrParam.inGdrInterval && pu.cs->isClean(pu.Y().topRight(), ChannelType::LUMA))
      || (pu.cs->picture->gdrParam.verBoundary == -1));
#endif

  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask = ~(scale - 1);

  const SubPic &curSubPic = pu.cs->pps->getSubPicFromPos(pu.lumaPos());

  int8_t neighBcw[2] = { BCW_DEFAULT, BCW_DEFAULT };

  const Position posLT[3] = { pu.Y().topLeft().offset(-1, 0), pu.Y().topLeft().offset(0, -1), pu.Y().topLeft().offset(-1, -1) };

#if GDR_ENABLED
  bool miSolid[4] = { false, false, false, false };
#endif

  for (int i = 0; i < 3; i++)
  {
    const Position pos = posLT[i];
    const PredictionUnit* puNeigh = pu.cs->getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
    if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
    if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
    {
      if (puNeigh->getMotionInfo(pos).refIdx[list] < 0)
      {
        continue;
      }

      MvField mvField = MvField(puNeigh->getMotionInfo(pos).mv[list], puNeigh->getMotionInfo(pos).refIdx[list]);
      Mv cMv = mvField.mv;
      cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

      if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        continue;
      }

      Position posCand(pos.x + cMv.getHor(), pos.y + cMv.getVer());
      posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
      posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
      posCand.x = posCand.x & mask;
      posCand.y = posCand.y & mask;

      if (curSubPic.getTreatedAsPicFlag())
      {
        if (!curSubPic.isContainingPos(posCand))
        {
          continue;
        }
      }

      const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);
#if JVET_AA0070_RRIBC
      if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
      if (!miCascaded.isInter)
#endif
      {
        continue;
      }
      int interDir = 0;
      int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
      Mv chainedMv[NUM_REF_PIC_LIST_01];
      chainedMv[REF_PIC_LIST_0].setZero();
      chainedMv[REF_PIC_LIST_1].setZero();

      deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);
      if (interDir == 0)
      {
        continue;
      }

      isAvailable[0] = true;
      mi[0] = miCascaded;
      mi[0].mv[0] = chainedMv[0];
      mi[0].mv[1] = chainedMv[1];
      mi[0].refIdx[0] = chainedRefIdx[0];
      mi[0].refIdx[1] = chainedRefIdx[1];
      mi[0].interDir = interDir;
      neighBcw[0] = BCW_DEFAULT;

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        miSolid[0] = pu.cs->isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
      }
#endif

      break;
    }
  }

  const Position posRT[2] = { pu.Y().topRight().offset(1, -1), pu.Y().topRight().offset(0, -1) };

  for (int i = 0; i < 2; i++)
  {
    const Position pos = posRT[i];
    const PredictionUnit* puNeigh = pu.cs->getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
    if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
    if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
    {
      if (puNeigh->getMotionInfo(pos).refIdx[list] < 0)
      {
        continue;
      }

      MvField mvField = MvField(puNeigh->getMotionInfo(pos).mv[list], puNeigh->getMotionInfo(pos).refIdx[list]);
      Mv cMv = mvField.mv;
      cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

      if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        continue;
      }
      Position posCand(pos.x + cMv.getHor(), pos.y + cMv.getVer());
      posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
      posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
      posCand.x = posCand.x & mask;
      posCand.y = posCand.y & mask;

      if (curSubPic.getTreatedAsPicFlag())
      {
        if (!curSubPic.isContainingPos(posCand))
        {
          continue;
        }
      }

      const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);
#if JVET_AA0070_RRIBC
      if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
      if (!miCascaded.isInter)
#endif
      {
        continue;
      }
      int interDir = 0;
      int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
      Mv chainedMv[NUM_REF_PIC_LIST_01];
      chainedMv[REF_PIC_LIST_0].setZero();
      chainedMv[REF_PIC_LIST_1].setZero();

      deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);
      if (interDir == 0)
      {
        continue;
      }

      isAvailable[1] = true;
      mi[1] = miCascaded;
      mi[1].mv[0] = chainedMv[0];
      mi[1].mv[1] = chainedMv[1];
      mi[1].refIdx[0] = chainedRefIdx[0];
      mi[1].refIdx[1] = chainedRefIdx[1];
      mi[1].interDir = interDir;
      neighBcw[1] = BCW_DEFAULT;

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        miSolid[1] = pu.cs->isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
      }
#endif

      break;
    }
  }

  bool doskip = false;
  if (isAvailable[0] || isAvailable[1])
  {
    const Position posLB[2] = { pu.Y().bottomLeft().offset(-1, 1), pu.Y().bottomLeft().offset(-1, 0) };

    for (int i = 0; i < 2; i++)
    {
      const Position pos = posLB[i];
      const PredictionUnit* puNeigh = pu.cs->getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
      if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
      if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
      {
        if (puNeigh->getMotionInfo(pos).refIdx[list] < 0)
        {
          continue;
        }

        MvField mvField = MvField(puNeigh->getMotionInfo(pos).mv[list], puNeigh->getMotionInfo(pos).refIdx[list]);
        Mv cMv = mvField.mv;
        cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

        if (!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
        {
          continue;
        }

        Position posCand(pos.x + cMv.getHor(), pos.y + cMv.getVer());
        posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
        posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
        posCand.x = posCand.x & mask;
        posCand.y = posCand.y & mask;

        if (curSubPic.getTreatedAsPicFlag())
        {
          if (!curSubPic.isContainingPos(posCand))
          {
            continue;
          }
        }

        const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);
#if JVET_AA0070_RRIBC
        if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
        if (!miCascaded.isInter)
#endif
        {
          continue;
        }
        int interDir = 0;
        int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
        Mv chainedMv[NUM_REF_PIC_LIST_01];
        chainedMv[REF_PIC_LIST_0].setZero();
        chainedMv[REF_PIC_LIST_1].setZero();

        deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);
        if (interDir == 0)
        {
          continue;
        }

        isAvailable[2] = true;
        mi[2] = miCascaded;
        mi[2].mv[0] = chainedMv[0];
        mi[2].mv[1] = chainedMv[1];
        mi[2].refIdx[0] = chainedRefIdx[0];
        mi[2].refIdx[1] = chainedRefIdx[1];
        mi[2].interDir = interDir;

#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          miSolid[2] = pu.cs->isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
        }
#endif

        break;
      }
    }

    if ((isAvailable[0] && isAvailable[1]) || isAvailable[2])
    {
      if (slice.getPicHeader()->getEnableTMVPFlag())
      {
        //>> MTK colocated-RightBottom
          // offset the pos to be sure to "point" to the same position the uiAbsPartIdx would've pointed to
        Position posRB = pu.Y().bottomRight().offset(-3, -3);

        const PreCalcValues& pcv = *pu.cs->pcv;
        Position posC0;
        bool C0Avail = false;

        bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
        const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
        if (curSubPic.getTreatedAsPicFlag())
        {
          boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
            (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
        }
        if (boundaryCond)
        {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
          int posYInCtu = posRB.y & pcv.maxCUHeightMask;
          if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
          {
            posC0 = posRB.offset(4, 4);
            C0Avail = true;
          }
        }

        Mv        cColMv;
        int       refIdx = 0;

        bool existMV = false;

        if (list == 0 || (slice.isInterB() && list == 1))
        {
#if JVET_Y0134_TMVP_REFPIC
          existMV = C0Avail && getColocatedMVP(pu, RefPicList(list), posC0, cColMv, refIdx, false, true);
#else
          existMV = C0Avail && getColocatedMVP(pu, RefPicList(list), posC0, cColMv, refIdx, false);
#endif
        }

        if (existMV)
        {
          MvField mvField = MvField(cColMv, refIdx);
          Mv cMv = mvField.mv;
          cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
          const Picture* const pColPic = slice.getRefPic(RefPicList(list), mvField.refIdx);

          if (!(!pColPic || pColPic->isRefScaled(pu.cs->sps, pu.cs->pps)))
          {
            Position posCand(posC0.x + cMv.getHor(), posC0.y + cMv.getVer());
            posCand.x = Clip3(0, (int)pColPic->getPicWidthInLumaSamples() - 1, posCand.x);
            posCand.y = Clip3(0, (int)pColPic->getPicHeightInLumaSamples() - 1, posCand.y);
            posCand.x = posCand.x & mask;
            posCand.y = posCand.y & mask;

            if (!curSubPic.getTreatedAsPicFlag() || curSubPic.isContainingPos(posCand))
            {
              const MotionInfo& miCascaded = pColPic->cs->getMotionInfo(posCand);

#if JVET_AA0070_RRIBC
              if (!miCascaded.isInter || (miCascaded.isIBCmot && miCascaded.rribcFlipType))
#else
              if (!miCascaded.isInter)
#endif
              {
                int interDir = 0;
                int8_t chainedRefIdx[NUM_REF_PIC_LIST_01] = { -1, -1 };
                Mv chainedMv[NUM_REF_PIC_LIST_01];
                chainedMv[REF_PIC_LIST_0].setZero();
                chainedMv[REF_PIC_LIST_1].setZero();

                deriveChainedMVForAff(pu, list, mvField, miCascaded, interDir, chainedRefIdx, chainedMv);

                if (interDir != 0)
                {
                  if (chainedRefIdx[REF_PIC_LIST_0] >= 0)
                  {
                    mi[3].mv[0] = chainedMv[0];
                    mi[3].refIdx[0] = chainedRefIdx[0];
                    mi[3].interDir = 1;
                    isAvailable[3] = true;
#if INTER_LIC
                    mi[3].usesLIC = false;
#endif

#if GDR_ENABLED
                    if (isEncodeGdrClean)
                    {
                      bool posL0inCurPicSolid = pu.cs->isClean(posC0, ChannelType::LUMA);
                      bool posL0inRefPicSolid = pu.cs->isClean(posC0, REF_PIC_LIST_0, refIdx);

                      miSolid[3] = posL0inCurPicSolid && posL0inRefPicSolid;
                    }
#endif
                  }

                  if (chainedRefIdx[REF_PIC_LIST_1] >= 0)
                  {
                    mi[3].mv[1] = chainedMv[1];
                    mi[3].refIdx[1] = chainedRefIdx[1];
                    mi[3].interDir |= 2;
                    isAvailable[3] = true;
#if INTER_LIC
                    mi[3].usesLIC = false;
#endif

#if GDR_ENABLED
                    if (isEncodeGdrClean)
                    {
                      bool posL1inCurPicSolid = pu.cs->isClean(posC0, ChannelType::LUMA);
                      bool posL1inRefPicSolid = pu.cs->isClean(posC0, REF_PIC_LIST_1, refIdx);

                      miSolid[3] = (mi[3].interDir & 1) ? (miSolid[3] && posL1inCurPicSolid && posL1inRefPicSolid) : (posL1inCurPicSolid && posL1inRefPicSolid);
                    }
#endif
                  }
                }
              }
            }
          }
        }
      }
    }
    else
    {
      doskip = true;
    }
  }
  else
  {
    doskip = true;
  }

  //-------------------  insert model  -------------------//
  int order[6] = { 0, 1, 2, 3, 4, 5 };
  int modelNum = 6;
  int model[6][4] = {
    { 0, 1, 2 },          // 0:  LT, RT, LB
    { 0, 1, 3 },          // 1:  LT, RT, RB
    { 0, 2, 3 },          // 2:  LT, LB, RB
    { 1, 2, 3 },          // 3:  RT, LB, RB
    { 0, 1 },             // 4:  LT, RT
    { 0, 2 },             // 5:  LT, LB
  };

#if GDR_ENABLED
  bool modelSolid[6] =
  {
    miSolid[0] && miSolid[1] && miSolid[2],
    miSolid[0] && miSolid[1] && miSolid[3],
    miSolid[0] && miSolid[2] && miSolid[3],
    miSolid[1] && miSolid[2] && miSolid[3],
    miSolid[0] && miSolid[1],
    miSolid[0] && miSolid[2]
  };
#endif

  int verNum[6] = { 3, 3, 3, 3, 2, 2 };
  int startIdx = pu.cs->sps->getUseAffineType() ? 0 : 4;
  for (int idx = startIdx; idx < modelNum; idx++)
  {
    int modelIdx = order[idx];
#if AFFINE_MERGE_CAND_EXT
    if (!doskip)
    {
      if (getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx],
        ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx],
        affMrgCtx
#if GDR_ENABLED
        , isEncodeGdrClean, modelSolid
#endif
      ))
      {
        if (affMrgCtx.numValidMergeCand == mrgCandIdx)
        {
          affMrgCtx.numValidMergeCand++;
          return;
        }
        affMrgCtx.numValidMergeCand++;
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
#else
#if GDR_ENABLED
    if (!doskip)
    {
      getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affMrgCtx, isEncodeGdrClean, modelSolid);
#else
    if (!doskip)
    {
      getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affMrgCtx);
#endif
      if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
      {
        return;
      }

      // early termination
      if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
      {
        return;
      }
    }
#endif
#if AFFINE_MERGE_CAND_EXT && CMVP
    if (!((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag()))
    {
      if (idx == startIdx)
      {

        getChainedNonAdjCstMergeCand(pu, affMrgCtx, list, mrgCandIdx);

        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
#endif
    }
#if AFFINE_MERGE_CAND_EXT && CMVP
  if ((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag())
  {

    getChainedNonAdjCstMergeCand(pu, affMrgCtx, list, mrgCandIdx);

    if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
    {
      return;
    }

    if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
    {
      return;
    }
  }
#endif
  }
#endif

const int getAvailableAffineNeighboursForLeftPredictor( const PredictionUnit &pu, const PredictionUnit* npu[]
#if GPM_EXTENSION || AFFINE_MERGE_CAND_EXT
  , int neiIdx[]
#endif
)
{
  const Position posLB = pu.Y().bottomLeft();
  int num = 0;
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;

  const PredictionUnit *puLeftBottom = pu.cs->getPURestricted( posLB.offset( -1, 1 ), pu, pu.chType );
  if (puLeftBottom && puLeftBottom->isAffineBlock()
      && PU::isDiffMER(pu.lumaPos(), posLB.offset(-1, 1), plevel))
  {
#if GPM_EXTENSION
    neiIdx[num] = 3;
#endif
    npu[num++] = puLeftBottom;
    return num;
  }

  const PredictionUnit* puLeft = pu.cs->getPURestricted( posLB.offset( -1, 0 ), pu, pu.chType );
  if (puLeft && puLeft->isAffineBlock()
      && PU::isDiffMER(pu.lumaPos(), posLB.offset(-1, 0), plevel))
  {
#if GPM_EXTENSION
    neiIdx[num] = 0;
#endif
    npu[num++] = puLeft;
    return num;
  }

  return num;
}

const int getAvailableAffineNeighboursForAbovePredictor( const PredictionUnit &pu, const PredictionUnit* npu[], int numAffNeighLeft
#if GPM_EXTENSION || AFFINE_MERGE_CAND_EXT
  , int neiIdx[]
#endif
)
{
  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  int num = numAffNeighLeft;

  const PredictionUnit* puAboveRight = pu.cs->getPURestricted( posRT.offset( 1, -1 ), pu, pu.chType );
  if (puAboveRight && puAboveRight->isAffineBlock()
      && PU::isDiffMER(pu.lumaPos(), posRT.offset(1, -1), plevel))
  {
#if GPM_EXTENSION
    neiIdx[num] = 2;
#endif
    npu[num++] = puAboveRight;
    return num;
  }

  const PredictionUnit* puAbove = pu.cs->getPURestricted( posRT.offset( 0, -1 ), pu, pu.chType );
  if (puAbove && puAbove->isAffineBlock()
      && PU::isDiffMER(pu.lumaPos(), posRT.offset(0, -1), plevel))
  {
#if GPM_EXTENSION
    neiIdx[num] = 1;
#endif
    npu[num++] = puAbove;
    return num;
  }

  const PredictionUnit *puAboveLeft = pu.cs->getPURestricted( posLT.offset( -1, -1 ), pu, pu.chType );
  if (puAboveLeft && puAboveLeft->isAffineBlock()
      && PU::isDiffMER(pu.lumaPos(), posLT.offset(-1, -1), plevel))
  {
#if GPM_EXTENSION
    neiIdx[num] = 4;
#endif
    npu[num++] = puAboveLeft;
    return num;
  }

  return num;
}

#if JVET_AL0160_SBSMVP
bool PU::isInsertSubSmvp(const PredictionUnit& pu, AffineMergeCtx& affMrg, int affThres)
{
  if(!pu.cs->sps->getSpatialMVPEnabledFlag())
  {
    return false;
  }
  int numAff = getNeiAffNum(pu);
  return numAff < affThres;
}

int PU::getNeiAffNum(const PredictionUnit& pu)
{
  const PredictionUnit* neighbours[5] =
  {
    pu.cs->getPURestricted(pu.Y().topRight().offset(0, -1), pu, pu.chType),
    pu.cs->getPURestricted(pu.Y().bottomLeft().offset(-1, 0), pu, pu.chType),
    pu.cs->getPURestricted(pu.Y().topLeft().offset(-1, -1), pu, pu.chType),
    pu.cs->getPURestricted(pu.Y().topRight().offset(1, -1), pu, pu.chType),
    pu.cs->getPURestricted(pu.Y().bottomLeft().offset(-1, 1), pu, pu.chType),
  };

  int numAff = 0;
  for (auto puNei : neighbours)
  {
    if ((puNei && puNei->cu->affine && (!puNei->mergeFlag || puNei->mergeType != MergeType::SUBPU_ATMVP)))
    {
      numAff++;
    }
  }
  return numAff;
}

bool PU::deriveOneSubMv(const PredictionUnit& pu, Position neiPos,int sbSmvpType, MotionInfo& subMvInfo)
{
  const PredictionUnit* puNei = pu.cs->getPURestricted(neiPos, pu, pu.chType);
  if (!puNei)
  {
    return false;
  }
  else if (CU::isInter(*puNei->cu))
  {
    subMvInfo = puNei->getMotionInfo(neiPos);
  }
  else
  {
    return false;
  }

  if (subMvInfo.interDir <= 0 || !subMvInfo.isInter || subMvInfo.isIBCmot)
  {
    return false;
  }

  return true;
}

bool PU::isSubMvAvail(const PredictionUnit& pu, Position neiPos, int sbSmvpType, MotionInfo& subMvInfo, MotionInfo& fistSubMvInfo, bool& allTheSame, bool isFirstSubMv)
{
  if(!deriveOneSubMv(pu, neiPos,sbSmvpType, subMvInfo))
  {
    return false;
  }

  if (allTheSame)
  {
    if (isFirstSubMv)
    {
      fistSubMvInfo = subMvInfo;
    }
    else if (!checkSimilarMotion(fistSubMvInfo, subMvInfo))
    {
      allTheSame = false;
    }
  }

  return true;
}

bool PU::checkSimilarMotion(const MotionInfo& mvInfoA, const MotionInfo& mvInfoB, uint32_t mvdSimilarityThresh)
{
  if (mvInfoA.interDir != mvInfoB.interDir)
  {
    return false;
  }

  if (mvInfoA.interDir == 3)
  {
    if (mvInfoA.refIdx[0] != mvInfoB.refIdx[0] || mvInfoA.refIdx[1] != mvInfoB.refIdx[1])
    {
      return false;
    }
    Mv mvDiffL0 = mvInfoA.mv[0] - mvInfoB.mv[0];
    Mv mvDiffL1 = mvInfoA.mv[1] - mvInfoB.mv[1];

    if  (mvDiffL0.getAbsHor() < mvdSimilarityThresh && mvDiffL0.getAbsVer() < mvdSimilarityThresh
      && mvDiffL1.getAbsHor() < mvdSimilarityThresh && mvDiffL1.getAbsVer() < mvdSimilarityThresh)
    {
      return true;
    }
    else
    {
      return false;
    }
  }
  else if (mvInfoA.interDir == 1)
  {
    if (mvInfoA.refIdx[0] != mvInfoB.refIdx[0] )
    {
      return false;
    }
    Mv mvDiffL0 = mvInfoA.mv[0] - mvInfoB.mv[0];

    if (mvDiffL0.getAbsHor() < mvdSimilarityThresh && mvDiffL0.getAbsVer() < mvdSimilarityThresh)
    {
      return true;
    }
    else
    {
      return false;
    }
  }
  else if (mvInfoA.interDir == 2)
  {
    if (mvInfoA.refIdx[1] != mvInfoB.refIdx[1])
    {
      return false;
    }
    Mv mvDiffL1 = mvInfoA.mv[1] - mvInfoB.mv[1];

    if ( mvDiffL1.getAbsHor() < mvdSimilarityThresh && mvDiffL1.getAbsVer() < mvdSimilarityThresh)
    {
      return true;
    }
    else
    {
      return false;
    }
  }
  else
  {
    THROW("Invalid InterDir");
  }
}

void PU::setMotion2Buf(const PredictionUnit& pu, MergeCtx& mrgCtx, MotionInfo mi, MotionBuf &mb, int bufX, int bufY, int bufW, int bufH)
{
  CHECKD(mi.isInter != true || mi.interDir <= 0 , "Invalid neighbor Mi");
  mi.sliceIdx = pu.cs->slice->getIndependentSliceIdx();
  mi.isIBCmot = false;
#if INTER_LIC
  mi.usesLIC = false;
#endif
  mb.subBuf(g_miScaling.scale(Position{ bufX, bufY }), g_miScaling.scale(Size(bufW, bufH))).fill(mi);
  if (bufX == 0 && bufY == 0)
  {
    mrgCtx.interDirNeighbours[0] = mi.interDir;
    mrgCtx.mvFieldNeighbours[0][0].mv = mi.mv[0];
    mrgCtx.mvFieldNeighbours[0][0].refIdx = mi.refIdx[0];
    mrgCtx.mvFieldNeighbours[0][1].mv = mi.mv[1];
    mrgCtx.mvFieldNeighbours[0][1].refIdx = mi.refIdx[1];
  }
}

bool PU::getOneSbSmvpCand(const PredictionUnit& pu, MergeCtx& mrgCtx, int sbSmvpType)
{
  MotionBuf mb = mrgCtx.subSpatialPuMvpMiBuf[sbSmvpType];

  Position posLT = pu.Y().topLeft();
  int sbSize = 1 << ATMVP_SUB_BLOCK_SIZE;
  bool       allTheSame = true;
  MotionInfo subMvInfo;
  MotionInfo fistSubMvInfo;
  if(sbSmvpType == SUB_SMVP_TYPE_L)
  {
    for (int y = 0; y < pu.Y().height; y += sbSize)
    {
      Position neiPos =  posLT.offset(-sbSize, y);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame, y == 0))
      {
        return false;
      }
      setMotion2Buf(pu, mrgCtx, subMvInfo, mb, 0, y, pu.Y().width, sbSize);
    }
  }
  else if(sbSmvpType == SUB_SMVP_TYPE_T)
  {
    for (int x = 0; x < pu.Y().width; x += sbSize)
    {
      Position neiPos = posLT.offset(x, -sbSize);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame, x == 0))
      {
        return false;
      }
      setMotion2Buf(pu, mrgCtx, subMvInfo, mb, x, 0, sbSize, pu.Y().height);
    }
  }
  else if(sbSmvpType == SUB_SMVP_TYPE_TL)
  {
    Position neiPos = posLT.offset( -sbSize, -sbSize );
    if( !isSubMvAvail( pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame, true ) )
    {
      return false;
    }
    for( int y = 0; y < pu.Y().height; y += sbSize )
    {
      if( y < pu.Y().width )
      {
        setMotion2Buf( pu, mrgCtx, subMvInfo, mb, y, y, sbSize, sbSize );
      }
    }
    for (int k = 0; k < pu.Y().width - sbSize; k += sbSize)
    {
      Position neiPos = posLT.offset(k, -sbSize);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame))
      {
        return false;
      }
      for (int y = 0; y < pu.Y().height; y += sbSize)
      {
        for (int x = k + sbSize; x < pu.Y().width; x += sbSize)
        {
          if ( y != (x - sbSize - k))
          {
            continue;
          }
          setMotion2Buf(pu, mrgCtx, subMvInfo, mb, x, y, sbSize, sbSize);
        }
      }
    }
    for (int k = 0; k < pu.Y().height - sbSize; k += sbSize)
    {
      Position neiPos = posLT.offset(-sbSize, k);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame))
      {
        return false;
      }
      for (int y = k + sbSize; y < pu.Y().height; y += sbSize)
      {
        for (int x = 0; x < pu.Y().width; x += sbSize)
        {
          if ( y != (x + sbSize + k))
          {
            continue;
          }
          setMotion2Buf(pu, mrgCtx, subMvInfo, mb, x, y, sbSize, sbSize);
        }
      }
    }
  }
  else if(sbSmvpType == SUB_SMVP_TYPE_BL)
  {
    for (int k = sbSize; k < pu.Y().height + pu.Y().width; k += sbSize)
    {
      Position neiPos = posLT.offset(-sbSize, k);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame, k == sbSize))
      {
        return false;
      }
      for (int y = k - sbSize; y >= 0; y -= sbSize)
      {
        for (int x = 0; x <= k - sbSize; x += sbSize)
        {
          if (y >= pu.Y().height || x >= pu.Y().width)
          {
            continue;
          }
          if ( y != (k - sbSize - x))
          {
            continue;
          }
          setMotion2Buf(pu, mrgCtx, subMvInfo, mb, x, y, sbSize, sbSize);
        }
      }
    }
  }
  else if(sbSmvpType == SUB_SMVP_TYPE_TR)
  {
    for (int k = sbSize; k < pu.Y().width + pu.Y().height; k += sbSize)
    {
      Position neiPos = posLT.offset(k, -sbSize);
      if(!isSubMvAvail(pu, neiPos, sbSmvpType, subMvInfo, fistSubMvInfo, allTheSame, k == sbSize))
      {
        return false;
      }
      for (int y = 0; y <= k - sbSize; y += sbSize)
      {
        for (int x = k - sbSize; x >= 0; x -= sbSize)
        {
          if (y >= pu.Y().height || x >= pu.Y().width)
          {
            continue;
          }
          if ( x != (k - sbSize - y))
          {
            continue;
          }
          setMotion2Buf(pu, mrgCtx, subMvInfo, mb, x, y, sbSize, sbSize);
        }
      }
    }
  }
  else
  {
    THROW( "Invalid subSMVP type");
  }

  if (allTheSame)
  {
    return false;
  }

  return true;
}
#endif

#if AFFINE_MERGE_CAND_EXT || AFFINE_DMVR
void computeDeltaAndShift(const Position posLT, Mv firstMv, std::vector<RMVFInfo>& mvpInfoVecOri)
{
  g_pelBufOP.computeDeltaAndShift(posLT, firstMv, mvpInfoVecOri);
}

void computeDeltaAndShiftAddi(const Position posLT, Mv firstMv, std::vector<RMVFInfo>& mvpInfoVecOri, std::vector<RMVFInfo>& mvpInfoVecRes)
{
  g_pelBufOP.computeDeltaAndShiftAddi(posLT, firstMv, mvpInfoVecOri, mvpInfoVecRes);
}

void buildRegressionMatrix(std::vector<RMVFInfo>& mvpInfoVecOri, int64_t sumbb[2][3][3], int64_t sumeb[2][3], uint16_t addedSize)
{
  g_pelBufOP.buildRegressionMatrix(mvpInfoVecOri, sumbb, sumeb, addedSize);
}

static int getRMVFMSB(int64_t x)
{
  int msb = 0, bits = (sizeof(int64_t) << 3);
  int64_t y = 1;
  while (x > 1)
  {
    bits >>= 1;
    y = x >> bits;
    if (y)
    {
      x = y;
      msb += bits;
    }
  }
  msb += (int)y;
  return msb;
}

int64_t divideRMVF(int64_t numer, int64_t denom, int scale, bool isoffset) // out = numer/denom
{
  if (numer == 0 || denom == 1)
  {
    return numer;
  }
  int64_t d;
  const int64_t iShiftA2 = 6;
  const int64_t iAccuracyShift = 15;
  const int64_t iMaxVal = 63;
  int64_t iScaleShiftA2 = 0;
  int64_t iScaleShiftA1 = 0;

  uint8_t signA1 = numer < 0;
  uint8_t signA2 = denom < 0;

  numer = (signA1) ? -numer : numer;
  denom = (signA2) ? -denom : denom;
  if (isoffset)
  {
    denom = denom >> (3 * scale);
    if (!denom)
    {
      return numer;
    }
  }
  iScaleShiftA2 = getRMVFMSB(denom) - iShiftA2;

  if (iScaleShiftA2 < 0)
  {
    iScaleShiftA2 = 0;
  }
  int numerBitlength = getRMVFMSB(abs(numer));
  if (numerBitlength > 48)
  {
    iScaleShiftA1 = numerBitlength - 48;
  }
  int64_t iScaleShiftA = iScaleShiftA2 + iAccuracyShift - iScaleShiftA1;

  int64_t a2s = (denom >> iScaleShiftA2) > iMaxVal ? iMaxVal : (denom >> iScaleShiftA2);
  int64_t a1s = (numer >> iScaleShiftA1);
  int64_t aI64 = (a1s * (int64_t)g_rmvfMultApproxTbl[a2s]) >> (iScaleShiftA - 8 < 0 ? 0 : iScaleShiftA - 8);

  d = (signA1 + signA2 == 1) ? -aI64 : aI64;
  return Clip3(int64_t(-RMVF_PARAM_THRED), int64_t(RMVF_PARAM_THRED - 1), d);
}

void PU::xCalcRMVFParameters(std::vector<RMVFInfo>& mvpInfoVec, int64_t dMatrix[2][4], int64_t sumbbfinal[2][3][3], int64_t sumebfinal[2][3], uint8_t shift, uint16_t addedSize)
{
  int iNum = int(mvpInfoVec.size());
  uint8_t initShift = 3 * shift;
  uint8_t rightShift = 0;
  int64_t sumbb[2][3][3];
  int64_t sumeb[2][3];
  int64_t md[3][3];
  ////////////////// Extract statistics: Start
  //initialize values to zero
  if (!addedSize)
  {
    for (int c = 0; c < 2; c++)
    {
      for (int d = 0; d < 3; d++)
      {
        sumebfinal[c][d] = 0;
      }
      for (int d1 = 0; d1 < 3; d1++)
      {
        for (int d = 0; d < 3; d++)
        {
          sumbbfinal[c][d1][d] = 0;
        }
      }
    }
  }
  buildRegressionMatrix(mvpInfoVec, sumbbfinal, sumebfinal, addedSize);

  for (int c = 0; c < 2; c++)
  {
    for (int d = 0; d < 3; d++)
    {
      sumeb[c][d] = sumebfinal[c][d];
    }
    for (int d1 = 0; d1 < 3; d1++)
    {
      for (int d = 0; d < 3; d++)
      {
        sumbb[c][d1][d] = sumbbfinal[c][d1][d];
      }
    }
  }

  ////////////////// Extract statistics: End
  ////////////////// Extract Weight: Start
  bool bBadMatrix = false;
  int64_t det1 = 0;
  int64_t det2 = (sumbb[0][2][0]) * ((sumbb[0][0][1] * sumbb[0][1][2] - sumbb[0][1][1] * sumbb[0][0][2]))
    - (sumbb[0][2][1]) * ((sumbb[0][0][0] * sumbb[0][1][2] - sumbb[0][1][0] * sumbb[0][0][2]))
    + (sumbb[0][2][2]) * ((sumbb[0][0][0] * sumbb[0][1][1] - sumbb[0][1][0] * sumbb[0][0][1]));
  if (det2 == 0)
  {
    bBadMatrix = true;
  }
  for (int c = 0; c < 2; c++)
  {
    // 1) find matrix parameters with cross-component model
    // Find w[c][d]
    if (!bBadMatrix)
    {
      for (int d = 0; d < 3; d++)
      {
        // Initialize md matrix
        rightShift = d == 2 ? initShift : 0;
        for (int i = 0; i < 3; i++)
        {
          for (int j = 0; j < 3; j++)
          {
            md[i][j] = sumbb[0][i][j];
          }
        }
        // Replace coloumn D in md matrix
        for (int j = 0; j < 3; j++)
        {
          md[j][d] = sumeb[c][j];
        }
        det1 = (md[2][0]) * ((md[0][1] * md[1][2] - md[1][1] * md[0][2]) >> rightShift)
          - (md[2][1]) * ((md[0][0] * md[1][2] - md[1][0] * md[0][2]) >> rightShift)
          + (md[2][2]) * ((md[0][0] * md[1][1] - md[1][0] * md[0][1]) >> rightShift);
        dMatrix[c][d] = det1;

        // calcualte offset
        if (d == 2)
        {
          dMatrix[c][3] = det2;
        }
      } // for d
    }

    if (bBadMatrix)
    {
      // 2) Find simple weight and offset, with non-corss component between x and y, i.e.: MVx=weight[0]*x+offset[0], MVy=weight[1]*y+offset[1]
      for (int d = 0; d < 3; d++)
      {
        dMatrix[c][d] = 0;
      }
      int64_t det1 = (iNum * sumeb[c][c] - sumbb[c][c][2] * sumeb[c][2]);
      int64_t det2 = (iNum * sumbb[c][c][c] - sumbb[c][c][2] * sumbb[c][c][2]);
      if (det2 == 0)
      {
        dMatrix[c][c] = 0;
        det1 = 0;
        det2 = 1;
        dMatrix[c][3] = iNum;
      }
      else
      {
        dMatrix[c][c] = iNum * det1;
        dMatrix[c][3] = iNum * det2;
      }
      dMatrix[c][2] = det2 * sumeb[c][2] - det1 * sumbb[c][c][2];
    } // End "bBadMatrix"

  } // end "for c"
    ////////////////// Extract Weights: End
  return;
}
#endif

#if AFFINE_MERGE_CAND_EXT
int PU::getRMVFAffineGuideCand(const PredictionUnit& pu, const PredictionUnit& abovePU, AffineMergeCtx& affMrgCtx, std::vector<RMVFInfo> mvp[NUM_REF_PIC_LIST_01][MAX_NUM_REF], int mrgCandIdx
#if JVET_AG0276_NLIC
  , AltLMAffineMergeCtx* altAffineMergeCtx
#if INTER_LIC
  , AltLMAffineMergeCtx* altBRAffineMergeCtx
#endif
#endif
)
{
  int count = 0; // number of RMVF candidate added in this call
  const CodingStructure& cs = *pu.cs;

  int iNumPredDir = cs.slice->isInterP() ? 1 : 2;
  Mv cMV[2][3];
  Mv cMVOri[2][3];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool allowAltModel = true;
#endif
  std::vector<RMVFInfo> mvpInfoVec[2];
  std::vector<RMVFInfo> mvpInfoVecOri;

  bool available[2] = { false, false };
  //-- Collect non-adj affine subblock info
  Position anchorPosAbove = abovePU.Y().topLeft();
  Position neibPos;
  int stepsize = 1 << 3;
  int centerOfst = 2;
  int hSearchAbove = abovePU.Y().width;
  int vSearchAbove = abovePU.Y().height;
  size_t blkCnt = 0;
  size_t thred[2];

  const Position anchorPos = pu.Y().topLeft();
  bool enoughBlk[2] = { false, false };
  int startX = anchorPos.x - anchorPosAbove.x > RMVF_DISTANCE_THRED ? anchorPos.x - RMVF_DISTANCE_THRED - anchorPosAbove.x : 0;
  int endX = abovePU.Y().topRight().x - anchorPos.x > RMVF_DISTANCE_THRED ? hSearchAbove - (abovePU.Y().topRight().x - anchorPos.x - RMVF_DISTANCE_THRED) - 1 : hSearchAbove;
  int startY = anchorPos.y - anchorPosAbove.y > RMVF_DISTANCE_THRED ? anchorPos.y - RMVF_DISTANCE_THRED - anchorPosAbove.y : 0;
  int endY = abovePU.Y().bottomLeft().y - anchorPos.y > RMVF_DISTANCE_THRED ? vSearchAbove - (abovePU.Y().bottomLeft().y - anchorPos.y - RMVF_DISTANCE_THRED) - 1 : vSearchAbove;
  bool outsideX = anchorPos.x - abovePU.Y().topRight().x > RMVF_DISTANCE_THRED || anchorPosAbove.x - anchorPos.x >= RMVF_DISTANCE_THRED;
  bool outsideY = anchorPos.y - abovePU.Y().bottomLeft().y > RMVF_DISTANCE_THRED || anchorPosAbove.y - anchorPos.y >= RMVF_DISTANCE_THRED;
  PredictionUnit tempPU = abovePU;
  MotionBuf mb = tempPU.getMotionBuf();
  MotionInfo* mi = mb.buf;
  mi += (startY >> MIN_CU_LOG2) * mb.stride;
  if (!outsideX && !outsideY)
  {
    if (abovePU.interDir & 1)
    {
      thred[0] = RMVF_NUM_SUBBLK_THRED - mvp[REF_PIC_LIST_0][abovePU.refIdx[REF_PIC_LIST_0]].size();
      for (int i = startY; i < endY; i += stepsize)
      {
        for (int j = startX; j < endX; j += stepsize)
        {
          neibPos = anchorPosAbove.offset(j + centerOfst, i + centerOfst);
          mvpInfoVec[REF_PIC_LIST_0].push_back(RMVFInfo(mi[j >> MIN_CU_LOG2].mv[REF_PIC_LIST_0], neibPos, -1));
          blkCnt++;
          if (blkCnt == thred[0])
          {
            break;
          }
        }
        if (blkCnt == thred[0])
        {
          break;
        }
        mi += mb.stride;
      }
    }
    blkCnt = 0;
    mi = mb.buf;
    mi += (startY >> MIN_CU_LOG2) * mb.stride;
    if (abovePU.interDir & 2)
    {
      thred[1] = RMVF_NUM_SUBBLK_THRED - mvp[REF_PIC_LIST_1][abovePU.refIdx[REF_PIC_LIST_1]].size();
      for (int i = startY; i < endY; i += stepsize)
      {
        for (int j = startX; j < endX; j += stepsize)
        {
          neibPos = anchorPosAbove.offset(j + centerOfst, i + centerOfst);
          mvpInfoVec[REF_PIC_LIST_1].push_back(RMVFInfo(mi[j >> MIN_CU_LOG2].mv[REF_PIC_LIST_1], neibPos, -1));
          blkCnt++;
          if (blkCnt == thred[1])
          {
            break;
          }
        }
        if (blkCnt == thred[1])
        {
          break;
        }
        mi += mb.stride;
      }
    }
  }

  if (mvpInfoVec[REF_PIC_LIST_0].size() > 3)
  {
    enoughBlk[0] = true;
  }
  if (mvpInfoVec[REF_PIC_LIST_1].size() > 3)
  {
    enoughBlk[1] = true;
  }

  for (unsigned int list = 0; list < iNumPredDir; ++list)
  {
    RefPicList eRefPicList = list == 0 ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
    if (abovePU.interDir == 1 && eRefPicList == REF_PIC_LIST_1)
    {
      continue;
    }
    if (abovePU.interDir == 2 && eRefPicList == REF_PIC_LIST_0)
    {
      continue;
    }
    if (!enoughBlk[eRefPicList])
    {
      continue;
    }
    const Position posLT = pu.Y().topLeft();

    int64_t cMvX = 0, cMvY = 0;
    Mv cMv;
    Mv firstMv;
    int64_t parametersRMVF[2][4];
    firstMv.set(mvpInfoVec[eRefPicList][0].mvp.getHor(), mvpInfoVec[eRefPicList][0].mvp.getVer());
    computeDeltaAndShift(posLT, firstMv, mvpInfoVec[eRefPicList]);

    //-- Model with Linear Regression
    //-- Calculate RMVF parameters:
    int64_t sumbb[2][3][3];
    int64_t sumeb[2][3];
    int denumShift = (getRMVFMSB(mvpInfoVec[eRefPicList].size()) - 5);
    if (denumShift < 0)
    {
      denumShift = 0;
    }


    // top-left CPMV
    xCalcRMVFParameters(mvpInfoVec[eRefPicList], parametersRMVF, sumbb, sumeb, denumShift, 0);
    for (int i = 0; i < 2; i++)
    {
      parametersRMVF[0][i] = divideRMVF(parametersRMVF[0][i], parametersRMVF[0][3], denumShift, false);
      parametersRMVF[1][i] = divideRMVF(parametersRMVF[1][i], parametersRMVF[1][3], denumShift, false);
    }
    parametersRMVF[0][2] = divideRMVF(parametersRMVF[0][2], parametersRMVF[0][3], denumShift, true);
    parametersRMVF[1][2] = divideRMVF(parametersRMVF[1][2], parametersRMVF[1][3], denumShift, true);
    cMvX = parametersRMVF[0][2];
    cMvY = parametersRMVF[1][2];
    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    int iMvX = int(cMvX);
    int iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;
    cMVOri[list][0] = cMv;
    cMVOri[list][0].clipToStorageBitDepth();

    // top-right CPMV
    cMvX = parametersRMVF[0][0] * pu.lumaSize().width + parametersRMVF[0][2];
    cMvY = parametersRMVF[1][0] * pu.lumaSize().width + parametersRMVF[1][2];
    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    iMvX = int(cMvX);
    iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;

    cMVOri[list][1] = cMv;
    cMVOri[list][1].clipToStorageBitDepth();


    // bottom-left CPMV
    cMvX = parametersRMVF[0][1] * pu.lumaSize().height + parametersRMVF[0][2];
    cMvY = parametersRMVF[1][1] * pu.lumaSize().height + parametersRMVF[1][2];

    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    iMvX = int(cMvX);
    iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;

    cMVOri[list][2] = cMv;
    cMVOri[list][2].clipToStorageBitDepth();
    int refIdx = 0;

    refIdx = abovePU.refIdx[eRefPicList];
    if ((int)mvp[eRefPicList][refIdx].size() < 3)
    {
      available[eRefPicList] = true;
      cMV[list][0] = cMVOri[list][0];
      cMV[list][1] = cMVOri[list][1];
      cMV[list][2] = cMVOri[list][2];
      mvpInfoVec[eRefPicList].clear();
      mvpInfoVecOri.clear();
      continue;
    }
    for (int i = 0; i < (int)(mvp[eRefPicList][refIdx]).size(); i++)
    {
      mvpInfoVecOri.push_back(mvp[eRefPicList][refIdx][i]);
    }

    uint16_t addedSize = (uint16_t)mvpInfoVecOri.size();

    computeDeltaAndShiftAddi(posLT, firstMv, mvpInfoVecOri, mvpInfoVec[eRefPicList]);
    denumShift = (getRMVFMSB(mvpInfoVec[eRefPicList].size()) - 5);
    if (denumShift < 0)
    {
      denumShift = 0;
    }
    //-- Model with Linear Regression
    //-- Calculate RMVF parameters:
    //-- Generate prediction signal
    cMvX = 0, cMvY = 0;
    // top-left CPMV
    xCalcRMVFParameters(mvpInfoVec[eRefPicList], parametersRMVF, sumbb, sumeb, denumShift, addedSize);
    for (int i = 0; i < 2; i++)
    {
      parametersRMVF[0][i] = divideRMVF(parametersRMVF[0][i], parametersRMVF[0][3], denumShift, false);
      parametersRMVF[1][i] = divideRMVF(parametersRMVF[1][i], parametersRMVF[1][3], denumShift, false);
    }
    parametersRMVF[0][2] = divideRMVF(parametersRMVF[0][2], parametersRMVF[0][3], denumShift, true);
    parametersRMVF[1][2] = divideRMVF(parametersRMVF[1][2], parametersRMVF[1][3], denumShift, true);
    cMvX = parametersRMVF[0][2];
    cMvY = parametersRMVF[1][2];
    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    iMvX = int(cMvX);
    iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;
    cMV[list][0] = cMv;
    cMV[list][0].clipToStorageBitDepth();

    // top-right CPMV
    cMvX = parametersRMVF[0][0] * pu.lumaSize().width + parametersRMVF[0][2];
    cMvY = parametersRMVF[1][0] * pu.lumaSize().width + parametersRMVF[1][2];

    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    iMvX = int(cMvX);
    iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;

    cMV[list][1] = cMv;
    cMV[list][1].clipToStorageBitDepth();
    // bottom-left CPMV
    cMvX = parametersRMVF[0][1] * pu.lumaSize().height + parametersRMVF[0][2];
    cMvY = parametersRMVF[1][1] * pu.lumaSize().height + parametersRMVF[1][2];

    cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
    cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
    iMvX = int(cMvX);
    iMvY = int(cMvY);
    cMv = Mv(iMvX, iMvY);
    cMv >>= MAX_CU_DEPTH;

    cMV[list][2] = cMv;
    cMV[list][2].clipToStorageBitDepth();
    available[eRefPicList] = true;

    mvpInfoVec[eRefPicList].clear();
    mvpInfoVecOri.clear();
  }
  int8_t referenceidx[2];
  referenceidx[0] = abovePU.refIdx[0];
  referenceidx[1] = abovePU.refIdx[1];
  if (available[REF_PIC_LIST_0] || available[REF_PIC_LIST_1])
  {
#if JVET_AG0276_NLIC
    if (altAffineMergeCtx != nullptr && PU::isValidAltMergeCandidate(abovePU) && (altAffineMergeCtx->numValidMergeCand < ALT_AFF_MRG_MAX_NUM_CANDS))
    {
      int cnt = altAffineMergeCtx->numValidMergeCand;
      altAffineMergeCtx->affineType[cnt] = AffineModel::_6_PARAMS;
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        altAffineMergeCtx->mvFieldNeighbours[cnt][mvNum][0].setMvField(cMV[0][mvNum], referenceidx[0]);
        altAffineMergeCtx->mvFieldNeighbours[cnt][mvNum][1].setMvField(cMV[1][mvNum], referenceidx[1]);
      }
      altAffineMergeCtx->interDirNeighbours[cnt] = abovePU.interDir;
      altAffineMergeCtx->bcwIdx[cnt] = abovePU.cu->bcwIdx;
#if ENABLE_OBMC
      altAffineMergeCtx->obmcFlags[cnt] = abovePU.cu->affine ? abovePU.cu->obmcFlag : true;
#endif
      altAffineMergeCtx->altLMParaNeighbours[cnt] = abovePU.cu->altLMParaUnit;
      if (altAffineMergeCtx->xCheckSameAffMotion(pu, cnt))
      {
        altAffineMergeCtx->numValidMergeCand++;
      }
    }
#if INTER_LIC
    if (altBRAffineMergeCtx != nullptr && PU::isValidAltMergeCandidate(abovePU, true) && (altBRAffineMergeCtx->numValidMergeCand < ALT_AFF_MRG_MAX_NUM_CANDS))
    {
      int cnt = altBRAffineMergeCtx->numValidMergeCand;
      altBRAffineMergeCtx->affineType[cnt] = AffineModel::_6_PARAMS;
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        altBRAffineMergeCtx->mvFieldNeighbours[cnt][mvNum][0].setMvField(cMV[0][mvNum], referenceidx[0]);
        altBRAffineMergeCtx->mvFieldNeighbours[cnt][mvNum][1].setMvField(cMV[1][mvNum], referenceidx[1]);
      }
      altBRAffineMergeCtx->interDirNeighbours[cnt] = abovePU.interDir;
      altBRAffineMergeCtx->bcwIdx[cnt] = abovePU.cu->bcwIdx;
#if ENABLE_OBMC
      altBRAffineMergeCtx->obmcFlags[cnt] = abovePU.cu->affine ? abovePU.cu->obmcFlag : true;
#endif
      altBRAffineMergeCtx->altLMParaNeighbours[cnt] = abovePU.cu->altLMBRParaUnit;
      if (altBRAffineMergeCtx->xCheckSameAffMotion(pu, cnt))
      {
        altBRAffineMergeCtx->numValidMergeCand++;
      }
    }
#endif
#endif
#if JVET_AG0276_NLIC
    if (altAffineMergeCtx == nullptr && altBRAffineMergeCtx == nullptr && !xCPMVSimCheck(pu, affMrgCtx, cMV, abovePU.interDir, referenceidx, AffineModel::_6_PARAMS, BCW_DEFAULT))
#else
    if (!xCPMVSimCheck(pu, affMrgCtx, cMV, abovePU.interDir, referenceidx, AffineModel::_6_PARAMS, BCW_DEFAULT))
#endif
    {
      int i = affMrgCtx.numValidMergeCand;
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        affMrgCtx.mvFieldNeighbours[i][mvNum][0].setMvField(cMV[0][mvNum], referenceidx[0]);
        affMrgCtx.mvFieldNeighbours[i][mvNum][1].setMvField(cMV[1][mvNum], referenceidx[1]);
      }
      affMrgCtx.interDirNeighbours[i] = abovePU.interDir;
      affMrgCtx.affineType[i] = AffineModel::_6_PARAMS;
      affMrgCtx.mergeType[i] = MergeType::DEFAULT_N;
#if INTER_LIC
      affMrgCtx.bcwIdx[i] = abovePU.cu->bcwIdx;
#else
      affMrgCtx.bcwIdx[i] = BCW_DEFAULT;
#endif
#if INTER_LIC
      affMrgCtx.licFlags[i] = abovePU.cu->licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      affMrgCtx.loadLICParamFromPu(&abovePU, i, allowAltModel, affMrgCtx.licFlags[i]);
      affMrgCtx.licInheritPara[i] = false;
#endif
#endif
#if ENABLE_OBMC
      affMrgCtx.obmcFlags[i] = abovePU.cu->obmcFlag;
#endif
#if JVET_AL0160_SBSMVP
      affMrgCtx.colIdx[i] = 0;
#endif
      count++;
      if (affMrgCtx.numValidMergeCand == mrgCandIdx)
      {
        affMrgCtx.numValidMergeCand++;
        return count;
      }
      affMrgCtx.numValidMergeCand++;
      if (affMrgCtx.numValidMergeCand == affMrgCtx.maxNumMergeCand)
      {
        return count;
      }
    }
  }
  return count;
}

void PU::xReturnMvpVec(std::vector<RMVFInfo> mvp[NUM_REF_PIC_LIST_01][MAX_NUM_REF], const PredictionUnit& pu, const Position& pos)
{
  CodingStructure& cs = *pu.cs;
  const PredictionUnit* neibPU = NULL;
  Position neibPos = pos;
  neibPU = cs.getPURestricted(neibPos, pu, pu.chType);
  if (neibPU == NULL || !CU::isInter(*neibPU->cu)
#if GPM_EXTENSION
    || !neibPU->getMotionInfo(neibPos).isInter
#endif
    )
  {
    return;
  }
  const MotionInfo& neibMi = neibPU->getMotionInfo(neibPos);
  if (neibMi.refIdx[0] >= 0)
  {
    mvp[0][neibMi.refIdx[0]].push_back(RMVFInfo(neibMi.mv[0], neibPos, neibMi.refIdx[0]));
  }
  if (neibMi.refIdx[1] >= 0)
  {
    mvp[1][neibMi.refIdx[1]].push_back(RMVFInfo(neibMi.mv[1], neibPos, neibMi.refIdx[1]));
  }
}

void PU::collectNeiMotionInfo(std::vector<RMVFInfo> mvpInfoVec[NUM_REF_PIC_LIST_01][MAX_NUM_REF], const PredictionUnit& pu)
{
  Position anchorPos = pu.Y().topLeft();
  Position neibPos;

  int imHeight = pu.cs->slice->getPic()->lheight();
  int imWidth = pu.cs->slice->getPic()->lwidth();
  int hSearch = pu.Y().width;
  int vSearch = pu.Y().height;
  int horSearch = hSearch >> 1;
  int verSearch = vSearch >> 1;
  int stepsize = 4;
  if (pu.lumaSize().width > RMVF_CUSIZE_THRED)
  {
    stepsize = 8;
  }
  neibPos = anchorPos;
  if (neibPos.y - 2 >= 0)
  {
    neibPos = anchorPos.offset(-2, -2);
    for (int j = 0; j < hSearch; j += stepsize)
    {
      neibPos.x += stepsize;
      xReturnMvpVec(mvpInfoVec, pu, neibPos);
    }
    neibPos = anchorPos.offset(2, -2);
    int leftend = anchorPos.x - horSearch < 0 ? anchorPos.x : horSearch;
    for (int j = 0; j < leftend; j += stepsize)
    {
      neibPos.x -= stepsize;
      xReturnMvpVec(mvpInfoVec, pu, neibPos);
    }
    neibPos = anchorPos.offset(hSearch - 2, -2);
    int rightend = pu.Y().topRight().x + horSearch > imWidth - 1 ? imWidth - 1 - pu.Y().topRight().x : horSearch;
    rightend = pu.lumaSize().width == RMVF_DISTANCE_THRED ? 0 : rightend;
    for (int j = 0; j < rightend; j += stepsize)
    {
      neibPos.x += stepsize;
      xReturnMvpVec(mvpInfoVec, pu, neibPos);
    }
  }
  neibPos = anchorPos;
  stepsize = 4;
  if (pu.lumaSize().height > RMVF_CUSIZE_THRED)
  {
    stepsize = 8;
  }
  if (neibPos.x - 2 >= 0)
  {
    neibPos = anchorPos.offset(-2, -2);

    for (int i = 0; i < vSearch; i += stepsize)
    {
      neibPos.y += stepsize;
      xReturnMvpVec(mvpInfoVec, pu, neibPos);
    }
    neibPos = anchorPos.offset(-2, vSearch - 2);
    int belowend = pu.Y().bottomLeft().y + verSearch > imHeight - 1 ? imHeight - 1 - pu.Y().bottomLeft().y : verSearch;
    belowend = pu.lumaSize().height == RMVF_DISTANCE_THRED ? 0 : belowend;
    for (int j = 0; j < belowend; j += stepsize)
    {
      neibPos.y += stepsize;
      xReturnMvpVec(mvpInfoVec, pu, neibPos);
    }
  }
}

const int getNonAdjAvailableAffineNeighboursByDistance(const PredictionUnit& pu, const PredictionUnit* npu[], const int mrgCandStart, const int mrgCandIdx)
{
  const Position posLT = pu.Y().topLeft();
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  int            num = mrgCandStart;
  uint8_t   cntLeftCand = 0;
  uint8_t  cntAboveCand = 0;
  int      log2CtuSize = floorLog2(pu.cs->sps->getCTUSize());
  int      ctuX = ((posLT.x >> log2CtuSize) << log2CtuSize);
  int      ctuY = ((posLT.y >> log2CtuSize) << log2CtuSize);

  int       offsetX = 0;
  int       offsetY = 0;
  for (int pos = 1; pos < (AFF_NON_ADJACENT_DIST + 1); pos++)
  {
    bool isAboveAva = (cntAboveCand < AFF_MAX_NON_ADJACENT_INHERITED_CANDS);
    bool isLeftAva = (cntLeftCand < AFF_MAX_NON_ADJACENT_INHERITED_CANDS);
    for (int posA = 0; ; posA++)
    {
      offsetX = ((int)pu.Y().width) * (pos + 1 - posA);
      offsetY = -((int)pu.Y().height * pos) - 1;
      if (offsetX < (-((int)pu.Y().width * pos) - 1))
      {
        break;
      }

      const Position posTemp = PU::convertNonAdjAffineBlkPos(posLT.offset(offsetX, offsetY), ctuX, ctuY);
      if (posTemp == Position(-1, -1))
      {
        break;
      }
      const PredictionUnit* puTemp = pu.cs->getPURestricted(posTemp, pu, pu.chType);
      if (puTemp && puTemp->cu->affine && puTemp->mergeType == MergeType::DEFAULT_N
        && PU::isDiffMER(pu.lumaPos(), posTemp, plevel))
      {
        bool redudant = false;
        for (int i = 0; i < num; i++)
        {
          if (puTemp == npu[i])
          {
            redudant = true;
            break;
          }
        }
        if (!redudant && isAboveAva)
        {
          npu[num++] = puTemp;
          cntAboveCand++;

          isAboveAva = (cntAboveCand < AFF_MAX_NON_ADJACENT_INHERITED_CANDS);
          if (!isAboveAva)
          {
            break;
          }
        }
      }
    }

    for (int posL = 0; ; posL++)
    {
      offsetX = -((int)pu.Y().width * pos);
      offsetY = ((int)pu.Y().height) * (pos + 1 - posL) - 1;
      if (offsetY < (-((int)pu.Y().height * pos) - 1))
      {
        break;
      }

      const Position posTemp = PU::convertNonAdjAffineBlkPos(posLT.offset(offsetX, offsetY), ctuX, ctuY);
      if (posTemp == Position(-1, -1))
      {
        break;
      }
      const PredictionUnit* puTemp = pu.cs->getPURestricted(posTemp, pu, pu.chType);
      if (puTemp && puTemp->cu->affine && puTemp->mergeType == MergeType::DEFAULT_N
        && PU::isDiffMER(pu.lumaPos(), posTemp, plevel))
      {
        bool redudant = false;
        for (int i = 0; i < num; i++)
        {
          if (puTemp == npu[i])
          {
            redudant = true;
            break;
          }
        }
        if (!redudant && isLeftAva)
        {
          npu[num++] = puTemp;
          cntLeftCand++;

          isLeftAva = (cntLeftCand < AFF_MAX_NON_ADJACENT_INHERITED_CANDS);
          if (!isLeftAva)
          {
            break;
          }
        }
      }
    }
  }
  return num;
}

Position PU::convertNonAdjAffineBlkPos(const Position& pos, int curCtuX, int curCtuY)
{
  if (pos.x < 0 || pos.y < 0)
  {
    return Position(-1, -1);
  }

  PosType newX = pos.x;
  PosType newY = pos.y;
  if (newY < curCtuY && newX < curCtuX)
  {
    return Position(curCtuX - 1, curCtuY - 1);
  }

  if (newY < curCtuY && newX >= curCtuX)
  {
    return Position(newX, curCtuY - 1);
  }

  if (newY >= curCtuY && newX < curCtuX)
  {
    return Position(curCtuX - 1, newY);
  }

  newX = ((newX >> 4) << 4);
  newY = ((newY >> 4) << 4);

  return Position(newX, newY);
}
int PU::getMvDiffThresholdByWidthAndHeight(const PredictionUnit& pu, bool width)
{
  uint32_t numPixels = (width ? pu.lwidth() : pu.lheight());
  if (numPixels <= 8)
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 4;
  }
  else if (numPixels <= 32)
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 3;
  }
  else if (numPixels <= 64)
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 2;
  }
  else
  {
    return (1 << MV_FRACTIONAL_BITS_INTERNAL) >> 1;
  }
}

bool PU::xCPMVSimCheck(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx, Mv curCpmv[2][3], unsigned char curdir, const int8_t curRefIdx[2], const AffineModel curType, const int bcwIdx)
{
  if (affMrgCtx.numValidMergeCand == 0 || affMrgCtx.mergeType[affMrgCtx.numValidMergeCand - 1] != MergeType::DEFAULT_N)
  {
    return false;
  }
  int iDMvHorX[2], iDMvHorY[2], iDMvVerX[2], iDMvVerY[2], iMvScaleHor[2], iMvScaleVer[2];
  int iDMvHorXCand, iDMvHorYCand, iDMvVerXCand, iDMvVerYCand, iMvScaleHorCand, iMvScaleVerCand;
  Mv  mvLT, mvRT, mvLB;

  const int mvDifThldWidth = getMvDiffThresholdByWidthAndHeight(pu, true);
  const int mvDifThldHeight = getMvDiffThresholdByWidthAndHeight(pu, false);

  for (int l = 0; l < 2; l++)
  {
    if (curdir & (l + 1))
    {
      mvLT = curCpmv[l][0];
      mvRT = curCpmv[l][1];
      mvLB = curCpmv[l][2];
      iDMvHorX[l] = (mvRT - mvLT).getHor();
      iDMvHorY[l] = (mvRT - mvLT).getVer();
      if (curType == AffineModel::_6_PARAMS)
      {
        iDMvVerX[l] = (mvLB - mvLT).getHor();
        iDMvVerY[l] = (mvLB - mvLT).getVer();
      }
      else
      {
        iDMvVerX[l] = -iDMvHorY[l];
        iDMvVerY[l] = iDMvHorX[l];
      }

      iMvScaleHor[l] = mvLT.getHor();
      iMvScaleVer[l] = mvLT.getVer();
    }
    else
    {
      iDMvHorX[l] = iDMvHorY[l] = 0;
      iDMvVerX[l] = iDMvVerY[l] = 0;
      iMvScaleHor[l] = iMvScaleVer[l] = 0;
    }
  }


  for (uint32_t ui = 0; ui < affMrgCtx.numValidMergeCand; ui++)
  {
    bool isSimilar = true;
    unsigned char candDir = affMrgCtx.interDirNeighbours[ui];
    int8_t        candRefIdx[2];
    if ((affMrgCtx.mergeType[ui] != MergeType::DEFAULT_N) || (candDir != curdir))
    {
      continue;
    }
    candRefIdx[0] = affMrgCtx.mvFieldNeighbours[ui][0][0].refIdx;
    candRefIdx[1] = affMrgCtx.mvFieldNeighbours[ui][0][1].refIdx;

    if ((candDir == 3 && (curRefIdx[0] != candRefIdx[0] || curRefIdx[1] != candRefIdx[1]))
      || (candDir == 1 && curRefIdx[0] != candRefIdx[0]) || (candDir == 2 && curRefIdx[1] != candRefIdx[1]))
    {
      continue;
    }
    AffineModel candAffType = affMrgCtx.affineType[ui];
    for (int l = 0; l < 2; l++)
    {
      if (curdir & (l + 1))
      {
        mvLT = affMrgCtx.mvFieldNeighbours[ui][0][l].mv;
        mvRT = affMrgCtx.mvFieldNeighbours[ui][1][l].mv;
        mvLB = affMrgCtx.mvFieldNeighbours[ui][2][l].mv;
        iDMvHorXCand = (mvRT - mvLT).getHor();
        iDMvHorYCand = (mvRT - mvLT).getVer();
        if (candAffType == AffineModel::_6_PARAMS)
        {
          iDMvVerXCand = (mvLB - mvLT).getHor();
          iDMvVerYCand = (mvLB - mvLT).getVer();
        }
        else
        {
          iDMvVerXCand = -iDMvHorYCand;
          iDMvVerYCand = iDMvHorXCand;
        }

        iMvScaleHorCand = mvLT.getHor();
        iMvScaleVerCand = mvLT.getVer();

        int diffHorX = iDMvHorX[l] - iDMvHorXCand;
        int diffHorY = iDMvHorY[l] - iDMvHorYCand;
        int diffVerX = iDMvVerX[l] - iDMvVerXCand;
        int diffVerY = iDMvVerY[l] - iDMvVerYCand;
        int diffiMvScaleHor = iMvScaleHor[l] - iMvScaleHorCand;
        int diffiMvScaleVer = iMvScaleVer[l] - iMvScaleVerCand;

        if (abs(diffHorX) >= mvDifThldWidth || abs(diffHorY) >= mvDifThldWidth || abs(diffVerX) >= mvDifThldHeight
          || abs(diffVerY) >= mvDifThldHeight || abs(diffiMvScaleHor) >= 1
          || abs(diffiMvScaleVer) >= 1)
        {
          isSimilar = false;
        }
        if (!isSimilar)
        {
          break;
        }
      }
    }
    if (isSimilar)
    {
      return true;
    }
  }

  return false;
}

int PU::getNonAdjAffParaDivFun(int num1, int num2)
{
  int divTable[16] = { 0, 7, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0 };
  int x = floorLog2(num2);
  int normNum1 = (num2 << 4 >> x) & 15;
  int v = divTable[normNum1] | 8;
  x += (normNum1 != 0);
  int shift = 13 - x;
  int retVal = 0;
  if (shift < 0)
  {
    shift = -shift;
    int add = (1 << (shift - 1));
    retVal = (num1 * v + add) >> shift;
  }
  else
  {
    retVal = (num1 * v) << shift;
  }
  return (retVal >> (16 - MAX_CU_DEPTH));
}

bool PU::addNonAdjAffineConstructedCPMV(const PredictionUnit& pu, MotionInfo miNew[4], bool isAvaNew[4], Position pos[4], int8_t bcwId, AffineMergeCtx& affMrgCtx, int mrgCandIdx)
{
  if (!isAvaNew[0] || (!isAvaNew[1] && !isAvaNew[2]))
  {
    return true;
  }
  int  shift = MAX_CU_DEPTH;

  int posNeiX = pos[0].x;
  int posNeiY = pos[0].y;
  int posCurX = pu.Y().pos().x;
  int posCurY = pu.Y().pos().y;

  int curW = pu.Y().width;
  int curH = pu.Y().height;
  int neiW = pos[1].x - pos[0].x;
  int neiH = pos[2].y - pos[0].y;
  if (!isAvaNew[1])
  {
    neiW = pu.Y().topRight().x - pos[0].x;
  }
  if (!isAvaNew[2])
  {
    neiH = pu.Y().bottomLeft().y - pos[0].y;
  }

  bool isConverted = false;
  for (int modelIdx = 0; modelIdx < 3; modelIdx++)
  {
    if ((modelIdx == 1 && !isAvaNew[1]) || (modelIdx == 2 && !isAvaNew[2]))
    {
      continue;
    }
    Mv cMv[2][3];
    int8_t refIdx[2] = { -1, -1 };
    int dir = 0;
    AffineModel curType = AffineModel::_6_PARAMS;
#if INTER_LIC
    bool bLICFlag = false;
#endif
    for (int l = 0; l < 2; l++)
    {
      Mv mvLT, mvRT, mvLB;
      int iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;
      int horTmp, verTmp;

      mvLT = miNew[0].mv[l];
      mvRT = miNew[1].mv[l];
      mvLB = miNew[2].mv[l];

      int iMvScaleHor = mvLT.getHor() << shift;
      int iMvScaleVer = mvLT.getVer() << shift;
      iDMvHorX = getNonAdjAffParaDivFun((mvRT - mvLT).getHor(), neiW);
      iDMvHorY = getNonAdjAffParaDivFun((mvRT - mvLT).getVer(), neiW);
      iDMvVerX = getNonAdjAffParaDivFun((mvLB - mvLT).getHor(), neiH);
      iDMvVerY = getNonAdjAffParaDivFun((mvLB - mvLT).getVer(), neiH);

      if (!modelIdx && isAvaNew[0] && isAvaNew[1] && isAvaNew[2] && miNew[0].refIdx[l] >= 0
        && miNew[0].refIdx[l] == miNew[1].refIdx[l] && miNew[0].refIdx[l] == miNew[2].refIdx[l])
      {
#if INTER_LIC
        bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[1].usesLIC || miNew[2].usesLIC;
#endif
      }
      else if (modelIdx == 1 && isAvaNew[0] && isAvaNew[1] && miNew[0].refIdx[l] >= 0
        && miNew[0].refIdx[l] == miNew[1].refIdx[l])
      {
        iDMvVerX = -iDMvHorY;
        iDMvVerY = iDMvHorX;
#if INTER_LIC
        bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[1].usesLIC;
#endif
      }
      else if (modelIdx == 2 && isAvaNew[0] && isAvaNew[2] && miNew[0].refIdx[l] >= 0
        && miNew[0].refIdx[l] == miNew[2].refIdx[l])
      {
        iDMvHorX = iDMvVerY;
        iDMvHorY = -iDMvVerX;
#if INTER_LIC
        bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[2].usesLIC;
#endif
      }
      else
      {
        continue;
      }

      dir |= (l + 1);
      refIdx[l] = miNew[0].refIdx[l];

      horTmp = iMvScaleHor + iDMvHorX * (posCurX - posNeiX) + iDMvVerX * (posCurY - posNeiY);
      verTmp = iMvScaleVer + iDMvHorY * (posCurX - posNeiX) + iDMvVerY * (posCurY - posNeiY);
      cMv[l][0].hor = horTmp;
      cMv[l][0].ver = verTmp;
      cMv[l][0] >>= shift;
      cMv[l][0].clipToStorageBitDepth();

      horTmp = iMvScaleHor + iDMvHorX * (posCurX + curW - posNeiX) + iDMvVerX * (posCurY - posNeiY);
      verTmp = iMvScaleVer + iDMvHorY * (posCurX + curW - posNeiX) + iDMvVerY * (posCurY - posNeiY);
      cMv[l][1].hor = horTmp;
      cMv[l][1].ver = verTmp;
      cMv[l][1] >>= shift;
      cMv[l][1].clipToStorageBitDepth();

      {
        horTmp = iMvScaleHor + iDMvHorX * (posCurX - posNeiX) + iDMvVerX * (posCurY + curH - posNeiY);
        verTmp = iMvScaleVer + iDMvHorY * (posCurX - posNeiX) + iDMvVerY * (posCurY + curH - posNeiY);
        cMv[l][2].hor = horTmp;
        cMv[l][2].ver = verTmp;
        cMv[l][2] >>= shift;
        cMv[l][2].clipToStorageBitDepth();
      }
    }

    if (!dir)
    {
      continue;
    }
    if (xCPMVSimCheck(pu, affMrgCtx, cMv, dir, refIdx, curType, (dir == 3) ? bcwId : BCW_DEFAULT))
    {
      continue;
    }
    isConverted = true;
    for (int i = 0; i < 3; i++)
    {
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][i][0].mv = cMv[0][i];
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][i][0].refIdx = refIdx[0];

      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][i][1].mv = cMv[1][i];
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][i][1].refIdx = refIdx[1];
    }
    affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = dir;
    affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = curType;
    affMrgCtx.mergeType[affMrgCtx.numValidMergeCand] = MergeType::DEFAULT_N;
    affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand] = (dir == 3) ? bcwId : BCW_DEFAULT;
#if INTER_LIC
    affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = bLICFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
    affMrgCtx.setDefaultLICParamToCtx(affMrgCtx.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = true;
#endif
#if JVET_AL0160_SBSMVP
    affMrgCtx.colIdx[affMrgCtx.numValidMergeCand] = 0;
#endif
    affMrgCtx.numValidMergeCand++;

    if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
    {
      return false;
    }

    if (affMrgCtx.numValidMergeCand == affMrgCtx.maxNumMergeCand)
    {
      return false;
    }
    break;
  }

  return (!isConverted);
}

void PU::getNonAdjCstMergeCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx, const int mrgCandIdx)
{
  const CodingStructure& cs = *pu.cs;
  const Slice& slice = *pu.cs->slice;
  const uint32_t maxNumAffineMergeCand = slice.getPicHeader()->getMaxNumAffineMergeCand();
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const Position posLT[3] = { pu.Y().topLeft().offset(-1, -1), pu.Y().topLeft().offset(0, -1), pu.Y().topLeft().offset(-1, 0) };
  const Position posRT[2] = { pu.Y().topRight().offset(0, -1), pu.Y().topRight().offset(1, -1) };
  const Position posLB[2] = { pu.Y().bottomLeft().offset(-1, 0), pu.Y().bottomLeft().offset(-1, 1) };

  for (int i = 1; i < (AFF_NON_ADJACENT_DIST + 1); i++)
  {
    MotionInfo miNew[4];
    Position   posNew[4];
    bool       isAvailableNew[4] = { false, false, false, false };
    int8_t     neighBcwNew[2] = { BCW_DEFAULT, BCW_DEFAULT };

    const Position        posTRNew = Position(posRT[0].x, posRT[0].y - (i * ((int)pu.Y().height)));
    const PredictionUnit* puNeighTRNew = cs.getPURestricted(posTRNew, pu, pu.chType);
    if (puNeighTRNew && CU::isInter(*puNeighTRNew->cu) && PU::isDiffMER(pu.lumaPos(), posTRNew, plevel)
#if GPM_EXTENSION
      && puNeighTRNew->getMotionInfo(posTRNew).isInter
#endif
      )
    {
      isAvailableNew[1] = true;
      miNew[1] = puNeighTRNew->getMotionInfo(posTRNew);
      neighBcwNew[1] = puNeighTRNew->cu->bcwIdx;
      posNew[1] = posTRNew;
      CHECK(posTRNew.x < 0 || posTRNew.y < 0, "posTRNew < 0");
    }

    for (int j = 1; j < (AFF_NON_ADJACENT_DIST + 1); j++)
    {
      isAvailableNew[0] = false;
      isAvailableNew[2] = false;
      const Position        posLBNew = Position(posLB[0].x - (j * ((int)pu.Y().width)), posLB[0].y);
      const PredictionUnit* puNeighLBNew = cs.getPURestricted(posLBNew, pu, pu.chType);
      if (puNeighLBNew && CU::isInter(*puNeighLBNew->cu) && PU::isDiffMER(pu.lumaPos(), posLBNew, plevel)
#if GPM_EXTENSION
        && puNeighLBNew->getMotionInfo(posLBNew).isInter
#endif
        )
      {
        isAvailableNew[2] = true;
        miNew[2] = puNeighLBNew->getMotionInfo(posLBNew);
        posNew[2] = posLBNew;
        CHECK(posLBNew.x < 0 || posLBNew.y < 0, "posLBNew < 0");
      }

      PosType posX = isAvailableNew[2] ? posNew[2].x : (posLT[0].x - (j * ((int)pu.Y().width)));
      PosType posY = isAvailableNew[1] ? posNew[1].y : (posLT[0].y - (i * ((int)pu.Y().height)));
      if (posX < 0)
      {
        posX = isAvailableNew[1] ? posLT[1].x : -1;
      }
      if (posY < 0)
      {
        posY = isAvailableNew[2] ? posLT[2].y : -1;
      }

      const Position        posLTNew = Position(posX, posY);
      const PredictionUnit* puNeighLTNew = cs.getPURestricted(posLTNew, pu, pu.chType);
      if (puNeighLTNew && CU::isInter(*puNeighLTNew->cu) && PU::isDiffMER(pu.lumaPos(), posLTNew, plevel)
#if GPM_EXTENSION
        && puNeighLTNew->getMotionInfo(posLTNew).isInter
#endif
        )
      {
        isAvailableNew[0] = true;
        miNew[0] = puNeighLTNew->getMotionInfo(posLTNew);
        neighBcwNew[0] = puNeighLTNew->cu->bcwIdx;
        posNew[0] = posLTNew;
        CHECK(posLTNew.x < 0 || posLTNew.y < 0, "posLTNew < 0");
      }

      if (!addNonAdjAffineConstructedCPMV(pu, miNew, isAvailableNew, posNew, neighBcwNew[0], affMrgCtx, mrgCandIdx))
      {
        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
  }
}
#endif

#if AFFINE_DMVR
int PU::deriveAffineSubBlkSize(const int sz, const int minSbSz, const int deltaMvX, const int deltaMvY, const int shift)
{
  int sbSz = minSbSz;
  int maxSbSz = sz >> 0;
  CHECK(sbSz > maxSbSz, "this is not possible");
  if (deltaMvX == 0 && deltaMvY == 0)
  {
    sbSz = sz;
  }
  else
  {
    int maxDmv = std::max(abs(deltaMvX), abs(deltaMvY)) * sbSz;
    int thred = 1 << (shift - 1);
    while (maxDmv < thred && sbSz < maxSbSz)
    {
      sbSz <<= 1;
      maxDmv <<= 1;
    }
  }
  return sbSz;
}
void PU::deriveAffineCandFromMvField(Position posLT, const int width, const int height, std::vector<RMVFInfo> mvInfoVec, Mv mvAffi[3])
{
  int64_t cMvX = 0, cMvY = 0;
  Mv cMv;
  Mv firstMv;
  int64_t parametersRMVF[2][4];

  firstMv.set(mvInfoVec[0].mvp.getHor(), mvInfoVec[0].mvp.getVer());
  computeDeltaAndShift(posLT, firstMv, mvInfoVec);

  //-- Model with Linear Regression
  //-- Calculate RMVF parameters:
  int64_t sumbb[2][3][3];
  int64_t sumeb[2][3];

  int denumShift = (getRMVFMSB(mvInfoVec.size()) - 5);
  if (denumShift < 0)
  {
    denumShift = 0;
  }

  xCalcRMVFParameters(mvInfoVec, parametersRMVF, sumbb, sumeb, denumShift, 0);
  for (int i = 0; i < 2; i++)
  {
    parametersRMVF[0][i] = divideRMVF(parametersRMVF[0][i], parametersRMVF[0][3], denumShift, false);
    parametersRMVF[1][i] = divideRMVF(parametersRMVF[1][i], parametersRMVF[1][3], denumShift, false);
  }
  parametersRMVF[0][2] = divideRMVF(parametersRMVF[0][2], parametersRMVF[0][3], denumShift, true);
  parametersRMVF[1][2] = divideRMVF(parametersRMVF[1][2], parametersRMVF[1][3], denumShift, true);
  cMvX = parametersRMVF[0][2];
  cMvY = parametersRMVF[1][2];
  cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
  cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
  int iMvX = int(cMvX);
  int iMvY = int(cMvY);
  cMv = Mv(iMvX, iMvY);
  cMv >>= MAX_CU_DEPTH;
  mvAffi[0] = cMv;
  mvAffi[0].clipToStorageBitDepth();

  cMvX = parametersRMVF[0][0] * width + parametersRMVF[0][2];
  cMvY = parametersRMVF[1][0] * width + parametersRMVF[1][2];
  cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
  cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
  iMvX = int(cMvX);
  iMvY = int(cMvY);
  cMv = Mv(iMvX, iMvY);
  cMv >>= MAX_CU_DEPTH;

  mvAffi[1] = cMv;
  mvAffi[1].clipToStorageBitDepth();


  // bottom-left CPMV
  cMvX = parametersRMVF[0][1] * height + parametersRMVF[0][2];
  cMvY = parametersRMVF[1][1] * height + parametersRMVF[1][2];

  cMvX = (firstMv.getHor() << MAX_CU_DEPTH) + cMvX;
  cMvY = (firstMv.getVer() << MAX_CU_DEPTH) + cMvY;
  iMvX = int(cMvX);
  iMvY = int(cMvY);
  cMv = Mv(iMvX, iMvY);
  cMv >>= MAX_CU_DEPTH;

  mvAffi[2] = cMv;
  mvAffi[2].clipToStorageBitDepth();
}
#endif
#if AFFINE_MERGE_CAND_EXT || JVET_AG0276_NLIC
void PU::deriveAffineParametersFromMVs(const PredictionUnit& pu, const Mv acMvTemp[3], int* affinePara,
  AffineModel affModel)
{
  Mv        mvLT = acMvTemp[0];
  Mv        mvRT = acMvTemp[1];
  Mv        mvLB = acMvTemp[2];
  const int iBit = MAX_CU_DEPTH;
  int       iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;
  iDMvHorX = (mvRT - mvLT).getHor() << (iBit - g_aucLog2[pu.lwidth()]);
  iDMvHorY = (mvRT - mvLT).getVer() << (iBit - g_aucLog2[pu.lwidth()]);
  if (affModel == AffineModel::_6_PARAMS)
  {
    iDMvVerX = (mvLB - mvLT).getHor() << (iBit - g_aucLog2[pu.lheight()]);
    iDMvVerY = (mvLB - mvLT).getVer() << (iBit - g_aucLog2[pu.lheight()]);
  }
  else
  {
    iDMvVerX = -iDMvHorY;
    iDMvVerY = iDMvHorX;
  }

  affinePara[0] = iDMvHorX;
  affinePara[1] = iDMvVerX;
  affinePara[2] = iDMvHorY;
  affinePara[3] = iDMvVerY;
}
#endif
#if AFFINE_MERGE_CAND_EXT
void PU::deriveMVsFromAffineParameters(const PredictionUnit& pu, Mv rcMv[3], int* affinePara, const Mv& cBaseMv,
                                       const Position& cBasePos)
{
  int posCurX = pu.Y().pos().x;
  int posCurY = pu.Y().pos().y;

  int curW = pu.Y().width;
  int curH = pu.Y().height;

  int shift = MAX_CU_DEPTH;
  int iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;

  iDMvHorX = affinePara[0];
  iDMvVerX = affinePara[1];
  iDMvHorY = affinePara[2];
  iDMvVerY = affinePara[3];

  int iMvScaleHor = cBaseMv.getHor() << shift;
  int iMvScaleVer = cBaseMv.getVer() << shift;

  int horTmp, verTmp;

  // v0
  horTmp = iMvScaleHor + iDMvHorX * (posCurX - cBasePos.x) + iDMvVerX * (posCurY - cBasePos.y);
  verTmp = iMvScaleVer + iDMvHorY * (posCurX - cBasePos.x) + iDMvVerY * (posCurY - cBasePos.y);

  rcMv[0].hor = horTmp;
  rcMv[0].ver = verTmp;
  rcMv[0] >>= shift;
  // v1
  horTmp = iMvScaleHor + iDMvHorX * (posCurX + curW - cBasePos.x) + iDMvVerX * (posCurY - cBasePos.y);
  verTmp = iMvScaleVer + iDMvHorY * (posCurX + curW - cBasePos.x) + iDMvVerY * (posCurY - cBasePos.y);

  rcMv[1].hor = horTmp;
  rcMv[1].ver = verTmp;
  rcMv[1] >>= shift;
  // v2

  horTmp = iMvScaleHor + iDMvHorX * (posCurX - cBasePos.x) + iDMvVerX * (posCurY + curH - cBasePos.y);
  verTmp = iMvScaleVer + iDMvHorY * (posCurX - cBasePos.x) + iDMvVerY * (posCurY + curH - cBasePos.y);

  rcMv[2].hor = horTmp;
  rcMv[2].ver = verTmp;
  rcMv[2] >>= shift;
}

void PU::deriveCenterMVFromAffineParameters(const PredictionUnit& pu, Mv& rcMv, int* affinePara, const Mv& cBaseMv,
                                            const Position& cBasePos)
{
  int posCenterX = pu.Y().pos().x + (pu.Y().width >> 1);
  int posCenterY = pu.Y().pos().y + (pu.Y().height >> 1);

  int shift = MAX_CU_DEPTH;
  int iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;

  iDMvHorX = affinePara[0];
  iDMvVerX = affinePara[1];
  iDMvHorY = affinePara[2];
  iDMvVerY = affinePara[3];

  int iMvScaleHor = cBaseMv.getHor() << shift;
  int iMvScaleVer = cBaseMv.getVer() << shift;

  int horTmp, verTmp;

  horTmp = iMvScaleHor + iDMvHorX * (posCenterX - cBasePos.x) + iDMvVerX * (posCenterY - cBasePos.y);
  verTmp = iMvScaleVer + iDMvHorY * (posCenterX - cBasePos.x) + iDMvVerY * (posCenterY - cBasePos.y);

  rcMv.hor = horTmp;
  rcMv.ver = verTmp;

  rcMv >>= shift;
}

void PU::storeAffParas(int* affinePara)
{
  const int MinV        = -(1 << (AFF_PARA_STORE_BITS - 1));
  const int MaxV        = (1 << (AFF_PARA_STORE_BITS - 1)) - 1;
  const int roundingAdd = (1 << AFF_PARA_SHIFT) >> 1;
  affinePara[0]         = Clip3(MinV, MaxV,
                        affinePara[0] >= 0 ? ((affinePara[0] + roundingAdd) >> AFF_PARA_SHIFT)
                                                   : -((-affinePara[0] + roundingAdd) >> AFF_PARA_SHIFT));
  affinePara[1]         = Clip3(MinV, MaxV,
                        affinePara[1] >= 0 ? ((affinePara[1] + roundingAdd) >> AFF_PARA_SHIFT)
                                                   : -((-affinePara[1] + roundingAdd) >> AFF_PARA_SHIFT));
  affinePara[2]         = Clip3(MinV, MaxV,
                        affinePara[2] >= 0 ? ((affinePara[2] + roundingAdd) >> AFF_PARA_SHIFT)
                                                   : -((-affinePara[2] + roundingAdd) >> AFF_PARA_SHIFT));
  affinePara[3]         = Clip3(MinV, MaxV,
                        affinePara[3] >= 0 ? ((affinePara[3] + roundingAdd) >> AFF_PARA_SHIFT)
                                                   : -((-affinePara[3] + roundingAdd) >> AFF_PARA_SHIFT));
}

void PU::xGetAffineMvFromLUT(AffineMotionInfo* affHistInfo, int rParameters[4])
{
  rParameters[0] = affHistInfo->oneSetAffineParameters[0] << AFF_PARA_SHIFT;
  rParameters[1] = affHistInfo->oneSetAffineParameters[1] << AFF_PARA_SHIFT;
  rParameters[2] = affHistInfo->oneSetAffineParameters[2] << AFF_PARA_SHIFT;
  rParameters[3] = affHistInfo->oneSetAffineParameters[3] << AFF_PARA_SHIFT;
}

void PU::xGetAffineMvFromLUT(short affineParameters[4], int rParameters[4])
{
  rParameters[0] = affineParameters[0] << AFF_PARA_SHIFT;
  rParameters[1] = affineParameters[1] << AFF_PARA_SHIFT;
  rParameters[2] = affineParameters[2] << AFF_PARA_SHIFT;
  rParameters[3] = affineParameters[3] << AFF_PARA_SHIFT;
}

// Add affine candidates from LUT
// return true to early terminate

bool PU::checkLastAffineMergeCandRedundancy(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx)
{
  if (affMrgCtx.numValidMergeCand < 1)
  {
    return true;
  }

  const int CPMV_SIMILARITY_THREH = 1;
  const int PARA_SIMILARITY_THREH = 1;

  const int lastIdx = affMrgCtx.numValidMergeCand;
  if (affMrgCtx.mergeType[lastIdx] == MergeType::SUBPU_ATMVP)
  {
    return true;
  }

  for (int idx = 0; idx < affMrgCtx.numValidMergeCand; idx++)
  {
    if (affMrgCtx.mergeType[idx] == MergeType::SUBPU_ATMVP)
    {
      continue;
    }
    if (affMrgCtx.affineType[idx] != affMrgCtx.affineType[lastIdx])
    {
      continue;
    }
    CHECK(affMrgCtx.affineType[idx] != AffineModel::_6_PARAMS && affMrgCtx.affineType[idx] != AffineModel::_4_PARAMS,
          "Invalid parameter");

    if (affMrgCtx.interDirNeighbours[idx] != affMrgCtx.interDirNeighbours[lastIdx])
    {
      continue;
    }
    if (affMrgCtx.interDirNeighbours[idx] == 3 && affMrgCtx.bcwIdx[idx] != affMrgCtx.bcwIdx[lastIdx])
    {
      continue;
    }
#if INTER_LIC
    if (affMrgCtx.licFlags[idx] != affMrgCtx.licFlags[lastIdx])
    {
      continue;
    }
#endif
    if ((affMrgCtx.interDirNeighbours[lastIdx] & 1) != 0)
    {
      if (affMrgCtx.mvFieldNeighbours[idx][0][0].refIdx != affMrgCtx.mvFieldNeighbours[lastIdx][0][0].refIdx)
      {
        continue;
      }
      Mv  acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = affMrgCtx.mvFieldNeighbours[idx][0][0].mv;
      acMvTemp[1] = affMrgCtx.mvFieldNeighbours[idx][1][0].mv;
      acMvTemp[2] = affMrgCtx.mvFieldNeighbours[idx][2][0].mv;
      deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affMrgCtx.affineType[idx]);
      acMvTemp[0] = affMrgCtx.mvFieldNeighbours[lastIdx][0][0].mv;
      acMvTemp[1] = affMrgCtx.mvFieldNeighbours[lastIdx][1][0].mv;
      acMvTemp[2] = affMrgCtx.mvFieldNeighbours[lastIdx][2][0].mv;
      deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affMrgCtx.affineType[idx]);

      if (abs(affMrgCtx.mvFieldNeighbours[idx][0][0].mv.getHor()
              - affMrgCtx.mvFieldNeighbours[lastIdx][0][0].mv.getHor())
            > CPMV_SIMILARITY_THREH
          || abs(affMrgCtx.mvFieldNeighbours[idx][0][0].mv.getVer()
                 - affMrgCtx.mvFieldNeighbours[lastIdx][0][0].mv.getVer())
               > CPMV_SIMILARITY_THREH
          || abs(affinePara[0] - affineParaLast[0]) > PARA_SIMILARITY_THREH
          || abs(affinePara[2] - affineParaLast[2]) > PARA_SIMILARITY_THREH)
      {
        continue;
      }

      if (affMrgCtx.affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > PARA_SIMILARITY_THREH
            || abs(affinePara[3] - affineParaLast[3]) > PARA_SIMILARITY_THREH)
        {
          continue;
        }
      }
    }

    if ((affMrgCtx.interDirNeighbours[lastIdx] & 2) != 0)
    {
      if (affMrgCtx.mvFieldNeighbours[idx][0][1].refIdx != affMrgCtx.mvFieldNeighbours[lastIdx][0][1].refIdx)
      {
        continue;
      }
      Mv  acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = affMrgCtx.mvFieldNeighbours[idx][0][1].mv;
      acMvTemp[1] = affMrgCtx.mvFieldNeighbours[idx][1][1].mv;
      acMvTemp[2] = affMrgCtx.mvFieldNeighbours[idx][2][1].mv;
      deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affMrgCtx.affineType[idx]);
      acMvTemp[0] = affMrgCtx.mvFieldNeighbours[lastIdx][0][1].mv;
      acMvTemp[1] = affMrgCtx.mvFieldNeighbours[lastIdx][1][1].mv;
      acMvTemp[2] = affMrgCtx.mvFieldNeighbours[lastIdx][2][1].mv;
      deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affMrgCtx.affineType[idx]);

      if (abs(affMrgCtx.mvFieldNeighbours[idx][0][1].mv.getHor()
              - affMrgCtx.mvFieldNeighbours[lastIdx][0][1].mv.getHor())
            > CPMV_SIMILARITY_THREH
          || abs(affMrgCtx.mvFieldNeighbours[idx][0][1].mv.getVer()
                 - affMrgCtx.mvFieldNeighbours[lastIdx][0][1].mv.getVer())
               > CPMV_SIMILARITY_THREH
          || abs(affinePara[0] - affineParaLast[0]) > PARA_SIMILARITY_THREH
          || abs(affinePara[2] - affineParaLast[2]) > PARA_SIMILARITY_THREH)
      {
        continue;
      }

      if (affMrgCtx.affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > PARA_SIMILARITY_THREH
            || abs(affinePara[3] - affineParaLast[3]) > PARA_SIMILARITY_THREH)
        {
          continue;
        }
      }
    }

    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[lastIdx][mvNum][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[lastIdx][mvNum][1].setMvField(Mv(), -1);
    }
    affMrgCtx.interDirNeighbours[lastIdx] = 0;
    affMrgCtx.affineType[lastIdx]         = AffineModel::_4_PARAMS;
    affMrgCtx.mergeType[lastIdx]          = MergeType::DEFAULT_N;
    affMrgCtx.bcwIdx[lastIdx]             = BCW_DEFAULT;
#if INTER_LIC
    affMrgCtx.licFlags[lastIdx] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
    affMrgCtx.setDefaultLICParamToCtx(lastIdx);
#endif
#endif
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[lastIdx] = true;
#endif
#if JVET_AL0160_SBSMVP
    affMrgCtx.colIdx[lastIdx] = 0;
#endif
    return false;
  }
  return true;
}

bool PU::addMergeHMVPCandFromAffModel(const PredictionUnit& pu, MergeCtx& mrgCtx, const int& mrgCandIdx, int& cnt
#if GPM_EXTENSION
                                      ,
                                      const uint32_t mvdSimilarityThresh
#endif
)
{
  if ((pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag() || pu.cu->slice->getNumRefIdx(REF_PIC_LIST_1) == 0)
      && abs(pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0) - pu.cu->slice->getPOC()) == 1)
  {
    return false;
  }

#if JVET_Z0118_GDR
  bool isClean = pu.cs->isClean(pu.cu->Y().bottomRight(), ChannelType::LUMA);
#endif

  const PredictionUnit* npuGroup1[5];
  const PredictionUnit* npuGroup2[5];
  Position              posGroup1[5];
  Position              posGroup2[5];
  int                   numGroup1, numGroup2;
  numGroup1 = numGroup2 = 0;

  const int CHECKED_NEI_NUM = 5;

  const Position posLB = pu.Y().bottomLeft();
  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();

  Position neiPositions[5] = { posLB.offset(-2, -1), posRT.offset(-1, -2), posRT.offset(3, -2), posLB.offset(-2, 3),
                               posLT.offset(-2, -2) };

  int       iTotalAffHMVPCandNum      = 0;
  const int MAX_ALLOWED_AFF_HMVP_CAND = 1;

#if CMVP
  int blkSizeThresForAddCMVP = 128;
  uint32_t numCmvpCands = (pu.lumaSize().width + pu.lumaSize().height < blkSizeThresForAddCMVP) ? NUM_ADD_CMVP_CANDS : 0;
  const uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumMergeCand() + numCmvpCands;
#else
  const uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumMergeCand();
#endif
//#if AMVP_MERGE_MODE
//  RefPicList mergeRefList = REF_PIC_LIST_X;
//  RefPicList amvpRefList  = REF_PIC_LIST_X;
//  int        amvpPoc      = -1;
//  if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
//  {
//    mergeRefList = pu.amvpMergeModeFlag[0] ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
//    amvpRefList  = RefPicList(1 - mergeRefList);
//    amvpPoc      = pu.cu->slice->getRefPOC(amvpRefList, pu.refIdx[amvpRefList]);
//  }
//#endif
  for (int nei = 0; nei < CHECKED_NEI_NUM; nei++)
  {
    const PredictionUnit* puNei = pu.cs->getPURestricted(neiPositions[nei], pu, pu.chType);
    if (!puNei)
    {
      continue;
    }
    if (puNei->cu->predMode != MODE_INTER)
    {
      continue;
    }
    MotionInfo mvInfo = puNei->getMotionInfo(neiPositions[nei]);
    if (!mvInfo.isInter || mvInfo.interDir <= 0 || mvInfo.interDir > 3)
    {
      continue;
    }
    if (puNei->cu->affine && !(puNei->mergeFlag && puNei->mergeType != MergeType::DEFAULT_N))
    {
      posGroup1[numGroup1]   = neiPositions[nei];
      npuGroup1[numGroup1++] = puNei;
    }
    else
    {
      posGroup2[numGroup2]   = neiPositions[nei];
      npuGroup2[numGroup2++] = puNei;
    }
  }
  for (int iAffListIdx = 0; iAffListIdx < MAX_NUM_AFF_HMVP_CANDS && iTotalAffHMVPCandNum < MAX_ALLOWED_AFF_HMVP_CAND;
       iAffListIdx++)
  {
    for (int i = 0; i < numGroup1 && iTotalAffHMVPCandNum < MAX_ALLOWED_AFF_HMVP_CAND; i++)
    {
      const PredictionUnit* puNei  = npuGroup1[i];
      MotionInfo            mvInfo = puNei->getMotionInfo(posGroup1[i]);


      if (addOneMergeHMVPCandFromAffModel(pu, mrgCtx, cnt, pu.cs->motionLut.lutAff, iAffListIdx, mvInfo, posGroup1[i]
#if INTER_LIC
#if JVET_AG0276_NLIC
        , puNei->cu->licFlag || (puNei->cu->altLMFlag && puNei->cu->slice->getUseLIC())
#else
        , puNei->cu->licFlag
#endif
#endif
                                          ,mvInfo.interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if GPM_EXTENSION
        , mvdSimilarityThresh
#endif
                                          ))
      {
#if AMVP_MERGE_MODE
        int8_t candRefIdx[2];  
        candRefIdx[0] = mrgCtx.mvFieldNeighbours[cnt][0].refIdx;
        candRefIdx[1] = mrgCtx.mvFieldNeighbours[cnt][1].refIdx;

        bool isValidAmMode = checkIsValidMergeMvCand(pu, candRefIdx);

        if (!isValidAmMode)
        {
          mrgCtx.interDirNeighbours[cnt] = 0;
          mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
          mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);
          mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if INTER_LIC
          mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED && INTER_LIC
          mrgCtx.addHypNeighbours[cnt].clear();
#endif
          mrgCtx.useAltHpelIf[cnt] = false;
          continue;
        }
#if INTER_LIC
        if ((pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1]) && isValidAmMode)
        {
          int        amvpMergeCtxMergeDir = ((pu.amvpMergeModeFlag[0] == true) ? 1 : 2);
          RefPicList amvpRefList          = ((pu.amvpMergeModeFlag[0] == true) ? REF_PIC_LIST_1 : REF_PIC_LIST_0);
          mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
          mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
        }
#endif
#endif
        if (cnt == mrgCandIdx)
        {
            return true;
        }
        cnt++;
        if (cnt == maxNumMergeCand)
        {
          return true;
        }
        iTotalAffHMVPCandNum++;
      }
    }
    for (int i = 0; i < numGroup2 && iTotalAffHMVPCandNum < MAX_ALLOWED_AFF_HMVP_CAND; i++)
    {
      const PredictionUnit* puNei  = npuGroup2[i];
      MotionInfo            mvInfo = puNei->getMotionInfo(posGroup2[i]);

      if (addOneMergeHMVPCandFromAffModel(pu, mrgCtx, cnt, pu.cs->motionLut.lutAff, iAffListIdx, mvInfo, posGroup2[i]
#if INTER_LIC
#if JVET_AG0276_NLIC
        , puNei->cu->licFlag || (puNei->cu->altLMFlag && puNei->cu->slice->getUseLIC())
#else
        , puNei->cu->licFlag
#endif
#endif                                            
        ,mvInfo.interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if GPM_EXTENSION
        , mvdSimilarityThresh
#endif
      ))
      {
#if AMVP_MERGE_MODE
        int8_t candRefIdx[2];
        candRefIdx[0] = mrgCtx.mvFieldNeighbours[cnt][0].refIdx;
        candRefIdx[1] = mrgCtx.mvFieldNeighbours[cnt][1].refIdx;

        bool isValidAmMode = checkIsValidMergeMvCand(pu, candRefIdx);

        if (!isValidAmMode)
        {
          mrgCtx.interDirNeighbours[cnt] = 0;
          mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
          mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);
          mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if INTER_LIC
          mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED && INTER_LIC
          mrgCtx.addHypNeighbours[cnt].clear();
#endif
          mrgCtx.useAltHpelIf[cnt] = false;
          continue;
        }
#if INTER_LIC
        if ((pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1]) && isValidAmMode)
        {
          int        amvpMergeCtxMergeDir = ((pu.amvpMergeModeFlag[0] == true) ? 1 : 2);
          RefPicList amvpRefList          = ((pu.amvpMergeModeFlag[0] == true) ? REF_PIC_LIST_1 : REF_PIC_LIST_0);
          mrgCtx.interDirNeighbours[cnt] = amvpMergeCtxMergeDir;
          mrgCtx.mvFieldNeighbours[cnt][amvpRefList].setMvField(Mv(), -1);
        }
#endif
#endif
        if (cnt == mrgCandIdx)
        {
          {
            return true;
          }
        }
        cnt++;
        if (cnt == maxNumMergeCand)
        {
          return true;
        }
        iTotalAffHMVPCandNum++;
      }
    }
  }
  CHECK(iTotalAffHMVPCandNum > MAX_ALLOWED_AFF_HMVP_CAND, "Invalid number of aff-HMVP based merge candidates");
  return false;
}

bool PU::addOneMergeHMVPCandFromAffModel(const PredictionUnit& pu, MergeCtx& mrgCtx, int& cnt,
                                         static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int listIdx,
                                         const MotionInfo& mvInfo, Position neiPosition 
#if INTER_LIC
                                         ,bool bICflag
#endif
  ,int iGBiIdx, const uint32_t mvdSimilarityThresh)
{
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bICflag &= pu.cs->slice->getUseLIC();
#endif
  Mv  cMv[2];
  int HistParameters[2][4];
  mrgCtx.interDirNeighbours[cnt] = 0;
  mrgCtx.bcwIdx[cnt]             = BCW_DEFAULT;
#if INTER_LIC
  mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
  mrgCtx.useAltHpelIf[cnt] = false;
  mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
  mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);

  if ((mvInfo.interDir & 1) != 0)
  {
    CHECK(mvInfo.refIdx[0] == -1, "invalid Refidx");
    int idxInLUT = std::min((int) mvInfo.refIdx[0], MAX_NUM_AFFHMVP_ENTRIES_ONELIST - 1);
    int lutSize  = (int) lutAff[idxInLUT].size();
    if (listIdx >= lutSize || lutAff[idxInLUT][lutSize - 1 - listIdx].oneSetAffineParametersPattern == 0)
    {
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
    }
    else
    {
      AffineMotionInfo& affHistInfo = lutAff[idxInLUT][lutSize - 1 - listIdx];
      mrgCtx.interDirNeighbours[cnt] |= 1;
      xGetAffineMvFromLUT(&affHistInfo, HistParameters[0]);
      deriveCenterMVFromAffineParameters(pu, cMv[0], HistParameters[0], mvInfo.mv[0], neiPosition);
      mrgCtx.mvFieldNeighbours[cnt][0].setMvField(cMv[0], mvInfo.refIdx[0]);
    }
  }
  if ((mvInfo.interDir & 2) != 0)
  {
    CHECK(mvInfo.refIdx[1] == -1, "invalid Refidx");
    int idxInLUT =
      MAX_NUM_AFFHMVP_ENTRIES_ONELIST + std::min((int) mvInfo.refIdx[1], MAX_NUM_AFFHMVP_ENTRIES_ONELIST - 1);
    int lutSize = (int) lutAff[idxInLUT].size();
    if (listIdx >= lutSize || lutAff[idxInLUT][lutSize - 1 - listIdx].oneSetAffineParametersPattern == 0)
    {
      mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);
    }
    else
    {
      AffineMotionInfo& affHistInfo = lutAff[idxInLUT][lutSize - 1 - listIdx];
      mrgCtx.interDirNeighbours[cnt] |= 2;
      xGetAffineMvFromLUT(&affHistInfo, HistParameters[1]);
      deriveCenterMVFromAffineParameters(pu, cMv[1], HistParameters[1], mvInfo.mv[1], neiPosition);
      mrgCtx.mvFieldNeighbours[cnt][1].setMvField(cMv[1], mvInfo.refIdx[1]);
    }
  }
  if (mrgCtx.interDirNeighbours[cnt] == 0)
  {
    mrgCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED && INTER_LIC
    mrgCtx.addHypNeighbours[cnt].clear();
#endif
    mrgCtx.useAltHpelIf[cnt] = false;
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
    mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);
    return false;
  }
  mrgCtx.bcwIdx[cnt] = mrgCtx.interDirNeighbours[cnt] == 3 ? iGBiIdx : BCW_DEFAULT;

#if INTER_LIC
  mrgCtx.licFlags[cnt] = bICflag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif

#if NON_ADJACENT_MRG_CAND
  if (mrgCtx.xCheckSimilarMotion(cnt
#if GPM_EXTENSION
                                 ,
                                 mvdSimilarityThresh
#endif
                                 ))
  {
    mrgCtx.interDirNeighbours[cnt] = 0;
    mrgCtx.bcwIdx[cnt]             = BCW_DEFAULT;
#if INTER_LIC
    mrgCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if MULTI_HYP_PRED && INTER_LIC
    mrgCtx.addHypNeighbours[cnt].clear();
#endif
    mrgCtx.useAltHpelIf[cnt] = false;
    mrgCtx.mvFieldNeighbours[cnt][0].setMvField(Mv(), -1);
    mrgCtx.mvFieldNeighbours[cnt][1].setMvField(Mv(), -1);
    return false;
  }
#endif
  return true;
}

bool PU::addOneAffineMergeHMVPCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
                                   static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int listIdx,
                                   const MotionInfo& mvInfo, Position neiPosition, int iGBiIdx
#if INTER_LIC
                                   ,
                                   bool bICflag
#endif
)
{
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bICflag &= pu.cs->slice->getUseLIC();
#endif
  Mv  cMv[2][3];
  int aiHistParameters[2][4];
  affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = 0;
  if ((mvInfo.interDir & 1) != 0)
  {
    CHECK(mvInfo.refIdx[0] == -1, "invalid Refidx");
    int idxInLUT = std::min((int) mvInfo.refIdx[0], MAX_NUM_AFFHMVP_ENTRIES_ONELIST - 1);
    int lutSize  = (int) lutAff[idxInLUT].size();
    if (listIdx >= lutSize || lutAff[idxInLUT][lutSize - 1 - listIdx].oneSetAffineParametersPattern == 0)
    {
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][0].setMvField(Mv(), -1);
    }
    else
    {
      AffineMotionInfo& affHistInfo = lutAff[idxInLUT][lutSize - 1 - listIdx];
      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 1;
      xGetAffineMvFromLUT(&affHistInfo, aiHistParameters[0]);
      deriveMVsFromAffineParameters(pu, cMv[0], aiHistParameters[0], mvInfo.mv[0], neiPosition);
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(cMv[0][mvNum], mvInfo.refIdx[0]);
      }
    }
  }
  if ((mvInfo.interDir & 2) != 0)
  {
    CHECK(mvInfo.refIdx[1] == -1, "invalid Refidx");
    int idxInLUT =
      MAX_NUM_AFFHMVP_ENTRIES_ONELIST + std::min((int) mvInfo.refIdx[1], MAX_NUM_AFFHMVP_ENTRIES_ONELIST - 1);
    int lutSize = (int) lutAff[idxInLUT].size();
    if (listIdx >= lutSize || lutAff[idxInLUT][lutSize - 1 - listIdx].oneSetAffineParametersPattern == 0)
    {
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][1].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][1].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][1].setMvField(Mv(), -1);
    }
    else
    {
      AffineMotionInfo& affHistInfo = lutAff[idxInLUT][lutSize - 1 - listIdx];
      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 2;
      xGetAffineMvFromLUT(&affHistInfo, aiHistParameters[1]);
      deriveMVsFromAffineParameters(pu, cMv[1], aiHistParameters[1], mvInfo.mv[1], neiPosition);
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(cMv[1][mvNum], mvInfo.refIdx[1]);
      }
    }
  }
  if (affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] == 0)
  {
    return false;
  }
  affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = AffineModel::_6_PARAMS;

  affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand] =
    (affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] == 3) ? iGBiIdx : BCW_DEFAULT;

#if INTER_LIC
  affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = bICflag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
  affMrgCtx.setDefaultLICParamToCtx(affMrgCtx.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
  affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = true;
#endif

  if (checkLastAffineMergeCandRedundancy(pu, affMrgCtx))
  {
    return true;
  }
  return false;
}

bool PU::addOneInheritedHMVPAffineMergeCand(
  const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
  static_vector<AffineInheritInfo, MAX_NUM_AFF_INHERIT_HMVP_CANDS>& lutAffInherit, int listIdx)
{
#if INTER_LIC
  return false;//disable inherited HMVP affine candidates when LIC is enabled. The encoder may crash if both are enabled. Why?
#endif
  Mv  cMv[2][3];
  int aiHistParameters[2][4];

  int lutSize = (int) lutAffInherit.size();

  if (listIdx >= lutSize)
  {
    return false;
  }
  AffineInheritInfo& affHistInfo = lutAffInherit[lutSize - 1 - listIdx];

  affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = 0;

  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][0].setMvField(Mv(), -1);
  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][0].setMvField(Mv(), -1);
  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][0].setMvField(Mv(), -1);
  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][1].setMvField(Mv(), -1);
  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][1].setMvField(Mv(), -1);
  affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][1].setMvField(Mv(), -1);

  if (affHistInfo.oneSetAffineParametersPattern0 != 0 && affHistInfo.baseMV[0].refIdx != -1)
  {
    affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 1;
    xGetAffineMvFromLUT(affHistInfo.oneSetAffineParameters0, aiHistParameters[0]);
    deriveMVsFromAffineParameters(pu, cMv[0], aiHistParameters[0], affHistInfo.baseMV[0].mv, affHistInfo.basePos);
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(cMv[0][mvNum],
                                                                                    affHistInfo.baseMV[0].refIdx);
    }
  }

  if (affHistInfo.oneSetAffineParametersPattern1 != 0 && affHistInfo.baseMV[1].refIdx != -1)
  {
    affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 2;
    xGetAffineMvFromLUT(affHistInfo.oneSetAffineParameters1, aiHistParameters[1]);
    deriveMVsFromAffineParameters(pu, cMv[1], aiHistParameters[1], affHistInfo.baseMV[1].mv, affHistInfo.basePos);
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(cMv[1][mvNum],
                                                                                    affHistInfo.baseMV[1].refIdx);
    }
  }

  if (affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] == 0)
  {
    return false;
  }
  affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = AffineModel::_6_PARAMS;

  affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand] = BCW_DEFAULT;

#if INTER_LIC
  affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
  affMrgCtx.setDefaultLICParamToCtx(affMrgCtx.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
  affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = true;
#endif

  if (checkLastAffineMergeCandRedundancy(pu, affMrgCtx))
  {
    return true;
  }
  return false;
}

bool PU::addSpatialAffineMergeHMVPCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
                                       static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int affHMVPIdx,
                                       const PredictionUnit* neiPUs[], Position neiPositions[], int iNeiNum,
                                       const int mrgCandIdx)
{
  const Slice& slice = *pu.cs->slice;

  const uint32_t maxNumAffineMergeCand = slice.getPicHeader()->getMaxNumAffineMergeCand();

  for (int nei = 0; nei < iNeiNum; nei++)
  {
    const PredictionUnit* puNei = neiPUs[nei];
    CHECK(!neiPUs[nei], "Invalid neighbour PU");
    MotionInfo mvInfo = puNei->getMotionInfo(neiPositions[nei]);
    if (mvInfo.isIBCmot)
    {
      continue;
    }
    if (addOneAffineMergeHMVPCand(pu, affMrgCtx, lutAff, affHMVPIdx, mvInfo, neiPositions[nei],
                                  puNei->interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if INTER_LIC
                                  ,
                                  puNei->cu->licFlag
#endif
                                  ))
    {
      if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
      {
        affMrgCtx.numValidMergeCand++;
        return true;
      }

      affMrgCtx.numValidMergeCand++;

      // early termination
      if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
      {
        return true;
      }
    }
  }   // for nei
  return false;
}

bool PU::addSpatialAffineAMVPHMVPCand(PredictionUnit& pu, const RefPicList& eRefPicList, const int& refIdx,
                                      AffineAMVPInfo&                                          affiAMVPInfo,
                                      static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int iHMVPlistIdx,
                                      int neiIdx[], int iNeiNum, int aiNeibeInherited[], bool bFoundOne)
{
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
  if (affiAMVPInfo.numCand >= affiAMVPInfo.maxStorageSize)
#else
  if (affiAMVPInfo.numCand >= AMVP_MAX_NUM_CANDS)
#endif
  {
    return false;
  }

  const Slice&   slice = *pu.cs->slice;
  const Position posLB = pu.Y().bottomLeft();
  const Position posLT = pu.Y().topLeft();
  const Position posRT = pu.Y().topRight();

  Position neiPositions[5] = { posLB.offset(-2, -1), posRT.offset(-1, -2), posRT.offset(3, -2), posLB.offset(-2, 3),
                               posLT.offset(-2, -2) };

  const int currRefPOC = pu.cs->slice->getRefPic(eRefPicList, refIdx)->getPOC();

  AffineMotionInfo affHistInfo;
  int              idxInLUT =
    (int) eRefPicList * MAX_NUM_AFFHMVP_ENTRIES_ONELIST + std::min(refIdx, MAX_NUM_AFFHMVP_ENTRIES_ONELIST - 1);
  if (iHMVPlistIdx >= lutAff[idxInLUT].size())
  {
    return false;
  }
  affHistInfo = lutAff[idxInLUT][lutAff[idxInLUT].size() - 1 - iHMVPlistIdx];
  if (affHistInfo.oneSetAffineParametersPattern == 0)
  {
    return false;
  }

  Mv  cMv[3];
  int aiHistParameters[4];

  for (int idx = 0; idx < iNeiNum; idx++)
  {
    int nei = neiIdx[idx];
    if (aiNeibeInherited[nei])
    {
      continue;
    }
    aiNeibeInherited[nei]       = 1;
    const PredictionUnit* puNei = pu.cs->getPURestricted(neiPositions[nei], pu, pu.chType);
    if (!puNei || !CU::isInter(*pu.cu))
    {
      continue;
    }

    MotionInfo mvInfo = puNei->getMotionInfo(neiPositions[nei]);
    if (mvInfo.isIBCmot)
    {
      continue;
    }
    if (!mvInfo.isInter || mvInfo.interDir <= 0 || mvInfo.interDir > 3)
    {
      continue;
    }
    RefPicList selRefPicListIndex = eRefPicList;
    if (((mvInfo.interDir & (selRefPicListIndex + 1)) == 0)
        || ((slice.getRefPic(selRefPicListIndex, mvInfo.refIdx[selRefPicListIndex])->getPOC()) != currRefPOC))
    {
      selRefPicListIndex = RefPicList(1 - eRefPicList);
      if (((mvInfo.interDir & (selRefPicListIndex + 1)) == 0)
          || ((slice.getRefPic(selRefPicListIndex, mvInfo.refIdx[selRefPicListIndex])->getPOC()) != currRefPOC))
      {
        continue;
      }
    }

    xGetAffineMvFromLUT(&affHistInfo, aiHistParameters);
    deriveMVsFromAffineParameters(pu, cMv, aiHistParameters, mvInfo.mv[selRefPicListIndex], neiPositions[nei]);

    cMv[0].roundAffinePrecInternal2Amvr(pu.cu->imv);
    cMv[1].roundAffinePrecInternal2Amvr(pu.cu->imv);
    cMv[2].roundAffinePrecInternal2Amvr(pu.cu->imv);

    affiAMVPInfo.mvCandLT[affiAMVPInfo.numCand] = cMv[0];
    affiAMVPInfo.mvCandRT[affiAMVPInfo.numCand] = cMv[1];
    affiAMVPInfo.mvCandLB[affiAMVPInfo.numCand] = cMv[2];

    if (!checkLastAffineAMVPCandRedundancy(pu, affiAMVPInfo))
    {
      continue;
    }

    affiAMVPInfo.numCand++;

#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    if (affiAMVPInfo.numCand == affiAMVPInfo.maxStorageSize)
#else
    if (affiAMVPInfo.numCand == AMVP_MAX_NUM_CANDS)
#endif
    {
      return true;
    }
    if (bFoundOne)
    {
      return false;
    }
  }

  return false;
}
bool PU::checkLastAffineAMVPCandRedundancy(const PredictionUnit& pu, AffineAMVPInfo& affiAMVPInfo)
{
  if (affiAMVPInfo.numCand < 1)
  {
    return true;
  }

  const int CPMV_SIMILARITY_THREH = 0;
  const int lastIdx               = affiAMVPInfo.numCand;

  for (int idx = 0; idx < affiAMVPInfo.numCand; idx++)
  {
    if (abs(affiAMVPInfo.mvCandLT[idx].getHor() - affiAMVPInfo.mvCandLT[lastIdx].getHor()) > CPMV_SIMILARITY_THREH
        || abs(affiAMVPInfo.mvCandLT[idx].getVer() - affiAMVPInfo.mvCandLT[lastIdx].getVer()) > CPMV_SIMILARITY_THREH
        || abs(affiAMVPInfo.mvCandRT[idx].getHor() - affiAMVPInfo.mvCandRT[lastIdx].getHor()) > CPMV_SIMILARITY_THREH
        || abs(affiAMVPInfo.mvCandRT[idx].getVer() - affiAMVPInfo.mvCandRT[lastIdx].getVer()) > CPMV_SIMILARITY_THREH)
    {
      continue;
    }
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      if (abs(affiAMVPInfo.mvCandLB[idx].getHor() - affiAMVPInfo.mvCandLB[lastIdx].getHor()) > CPMV_SIMILARITY_THREH
          || abs(affiAMVPInfo.mvCandLB[idx].getVer() - affiAMVPInfo.mvCandLB[lastIdx].getVer()) > CPMV_SIMILARITY_THREH)
      {
        continue;
      }
    }
    return false;
  }
  return true;
}
#endif


void PU::getAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred, RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams,
#endif
    const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
#if AFFINE_MMVD
    int mrgCandIdx, bool isAfMmvd
#else
    const int mrgCandIdx
#endif
#if GPM_EXTENSION || INTER_LIC
                           , bool skipSbTmvp
#endif
                           )
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  const CodingStructure &cs = *pu.cs;
  const Slice &slice = *pu.cs->slice;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool allowAltModel = true;
#endif
  const uint32_t maxNumAffineMergeCand = slice.getPicHeader()->getMaxNumAffineMergeCand();
  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
#if GDR_ENABLED
  const bool isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
#endif

  for ( int i = 0; i < maxNumAffineMergeCand; i++ )
  {
    for ( int mvNum = 0; mvNum < 3; mvNum++ )
    {
      affMrgCtx.mvFieldNeighbours[i][mvNum][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[i][mvNum][1].setMvField(Mv(), -1);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        affMrgCtx.mvSolid[i][mvNum][0] = true;
        affMrgCtx.mvSolid[i][mvNum][1] = true;
        affMrgCtx.mvValid[i][mvNum][0] = true;
        affMrgCtx.mvValid[i][mvNum][1] = true;
      }
#endif
    }

    affMrgCtx.interDirNeighbours[i] = 0;
    affMrgCtx.affineType[i]         = AffineModel::_4_PARAMS;
    affMrgCtx.mergeType[i]          = MergeType::DEFAULT_N;
    affMrgCtx.bcwIdx[i]             = BCW_DEFAULT;
#if ENABLE_OBMC
    affMrgCtx.obmcFlags[i] = true;
#endif
#if INTER_LIC
    affMrgCtx.licFlags[i] = false;
#if JVET_AG0276_NLIC
    affMrgCtx.altLMFlag[i] = false;
    affMrgCtx.altLMParaNeighbours[i].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    affMrgCtx.setDefaultLICParamToCtx(i);
#endif
#endif
#if JVET_AL0160_SBSMVP
    affMrgCtx.colIdx[i] = 0;
#endif
  }
#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    MergeCtx &mrgCtx = *affMrgCtx.mrgCtx;
    for (int i = 0; i < MRG_MAX_NUM_CANDS; i++)
    {
      mrgCtx.mvSolid[i][0] = true;
      mrgCtx.mvSolid[i][1] = true;
      mrgCtx.mvValid[i][0] = true;
      mrgCtx.mvValid[i][1] = true;
    }
  }
#endif

  affMrgCtx.numValidMergeCand = 0;
  affMrgCtx.maxNumMergeCand = maxNumAffineMergeCand;
#if SKIP_ZERO_PAD_CAND
  affMrgCtx.numCandToTestEnc = maxNumAffineMergeCand;
#endif

  bool sbTmvpEnableFlag = slice.getSPS()->getSbTMVPEnabledFlag();
#if GPM_EXTENSION
  if(skipSbTmvp)
  {
    sbTmvpEnableFlag = false;
  }
#endif
  bool isAvailableSubPu = false;
#if GPM_EXTENSION || INTER_LIC
  if (sbTmvpEnableFlag && slice.getPicHeader()->getEnableTMVPFlag() && !skipSbTmvp)
#else
  if (sbTmvpEnableFlag && slice.getPicHeader()->getEnableTMVPFlag())
#endif
  {
    MergeCtx mrgCtx = *affMrgCtx.mrgCtx;

    CHECK( mrgCtx.subPuMvpMiBuf.area() == 0 || !mrgCtx.subPuMvpMiBuf.buf, "Buffer not initialized" );
    mrgCtx.subPuMvpMiBuf.fill( MotionInfo() );

    int pos = 0;
    // Get spatial MV
    const Position posCurLB = pu.Y().bottomLeft();
    MotionInfo miLeft;

    //left
    const PredictionUnit* puLeft = cs.getPURestricted( posCurLB.offset( -1, 0 ), pu, pu.chType );
    const bool isAvailableA1 = puLeft && isDiffMER(pu.lumaPos(), posCurLB.offset(-1, 0), plevel) && pu.cu != puLeft->cu && CU::isInter( *puLeft->cu )
#if GPM_EXTENSION
      && puLeft->getMotionInfo(posCurLB.offset(-1, 0)).isInter
#endif
      ;
    if ( isAvailableA1 )
    {
#if INTER_LIC
      affMrgCtx.licFlags[pos] = false;
#endif
      miLeft = puLeft->getMotionInfo( posCurLB.offset( -1, 0 ) );
      // get Inter Dir
      mrgCtx.interDirNeighbours[pos] = miLeft.interDir;

      // get Mv from Left
      mrgCtx.mvFieldNeighbours[pos][0].setMvField(miLeft.mv[0], miLeft.refIdx[0]);

      if ( slice.isInterB() )
      {
        mrgCtx.mvFieldNeighbours[pos][1].setMvField(miLeft.mv[1], miLeft.refIdx[1]);
      }
#if GDR_ENABLED
      // check if the (puLeft) is in clean area
      if (isEncodeGdrClean)
      {
        mrgCtx.mvSolid[pos][0] = cs.isClean(puLeft->Y().bottomRight(), ChannelType::LUMA);
        mrgCtx.mvSolid[pos][1] = cs.isClean(puLeft->Y().bottomRight(), ChannelType::LUMA);
      }
#endif
      pos++;
    }

    mrgCtx.numValidMergeCand = pos;

    isAvailableSubPu = getInterMergeSubPuMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        refineTmvpInterPred, refineTmvpSbTmvpParams, refineTmvpSbTmvpSubParams,
#endif
        pu, mrgCtx, pos, 0);
    if ( isAvailableSubPu )
    {
      for ( int mvNum = 0; mvNum < 3; mvNum++ )
      {
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(
          mrgCtx.mvFieldNeighbours[pos][0].mv, mrgCtx.mvFieldNeighbours[pos][0].refIdx);
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(
          mrgCtx.mvFieldNeighbours[pos][1].mv, mrgCtx.mvFieldNeighbours[pos][1].refIdx);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          affMrgCtx.mvSolid[affMrgCtx.numValidMergeCand][mvNum][0] = mrgCtx.mvSolid[pos][0];
          affMrgCtx.mvSolid[affMrgCtx.numValidMergeCand][mvNum][1] = mrgCtx.mvSolid[pos][1];
        }
#endif
      }
      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = mrgCtx.interDirNeighbours[pos];
      affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = AffineModel::NUM;
      affMrgCtx.mergeType[affMrgCtx.numValidMergeCand]  = MergeType::SUBPU_ATMVP;
#if AFFINE_MMVD
      mrgCandIdx += (isAfMmvd && mrgCandIdx >= 0 ? 1 : 0);
#endif
      if ( affMrgCtx.numValidMergeCand == mrgCandIdx )
      {
        return;
      }

      affMrgCtx.numValidMergeCand++;

      // early termination
      if ( affMrgCtx.numValidMergeCand == maxNumAffineMergeCand )
      {
        return;
      }
    }
  }

#if JVET_AL0160_SBSMVP
#if GPM_EXTENSION
  if (!skipSbTmvp)
#endif
  if(isInsertSubSmvp(pu, affMrgCtx, 2))
  {
    MergeCtx mrgCtx = *affMrgCtx.mrgCtx;

    int pos = 0;
    for (int sbSmvpType = 0; sbSmvpType < NUM_SUB_SMVP; sbSmvpType++)
    {
      CHECK(mrgCtx.subSpatialPuMvpMiBuf[sbSmvpType].area() == 0 || !mrgCtx.subSpatialPuMvpMiBuf[sbSmvpType].buf, "Buffer not initialized");
      mrgCtx.subSpatialPuMvpMiBuf[sbSmvpType].fill(MotionInfo());

      if (getOneSbSmvpCand(pu, mrgCtx, sbSmvpType))
      {
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(mrgCtx.mvFieldNeighbours[pos][0].mv, mrgCtx.mvFieldNeighbours[pos][0].refIdx);
          affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(mrgCtx.mvFieldNeighbours[pos][1].mv, mrgCtx.mvFieldNeighbours[pos][1].refIdx);
        }

        affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = mrgCtx.interDirNeighbours[pos];

        affMrgCtx.colIdx[affMrgCtx.numValidMergeCand] = -1 - sbSmvpType;

        if (affMrgCtx.xCheckSimilarSbTMVP(pu, affMrgCtx.numValidMergeCand))
        {
          for (int mvNum = 0; mvNum < 3; mvNum++)
          {
            affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(Mv(), -1);
            affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(Mv(), -1);
          }
          affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = 0;
          affMrgCtx.colIdx[affMrgCtx.numValidMergeCand] = 0;
          continue;
        }

        affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = AffineModel::NUM;
        affMrgCtx.mergeType[affMrgCtx.numValidMergeCand] = MergeType::SUBPU_ATMVP;

#if AFFINE_MMVD
        mrgCandIdx += (isAfMmvd && mrgCandIdx >= 0 ? 1 : 0);
#endif
        if (affMrgCtx.numValidMergeCand == mrgCandIdx)
        {
          return;
        }

        affMrgCtx.numValidMergeCand++;
        // early termination
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
  }
#endif

  if ( slice.getSPS()->getUseAffine() )
  {
    ///> Start: inherited affine candidates
#if AFFINE_MERGE_CAND_EXT
    const PredictionUnit* npu[5 + AFF_MAX_NON_ADJACENT_INHERITED_CANDS * 2];
#else
    const PredictionUnit* npu[5];
#endif
#if GPM_EXTENSION || AFFINE_MERGE_CAND_EXT
    const int CHECKED_NEI_NUM = 7;
    int numGroup2 = 0;
    int neiIdx[CHECKED_NEI_NUM] = { 0 };
    int aiNeibeInherited[CHECKED_NEI_NUM] = { 0 };
    const PredictionUnit* npuGroup2[CHECKED_NEI_NUM];
    Position posGroup2[CHECKED_NEI_NUM];

    const Position posLB = pu.Y().bottomLeft();
    const Position posLT = pu.Y().topLeft();
    const Position posRT = pu.Y().topRight();

    const Position neiPositions[CHECKED_NEI_NUM] = { posLB.offset(-2, -1), posRT.offset(-1, -2), posRT.offset(3, -2), posLB.offset(-2, 3), posLT.offset(-2, -2),
                                                     posLT.offset(-2, 1), posLT.offset(1, -2) };

    int numAffNeighLeft = getAvailableAffineNeighboursForLeftPredictor(pu, npu, neiIdx);
    if (numAffNeighLeft > 0)
    {
      aiNeibeInherited[neiIdx[0]] = 1;
    }

    int numAffNeigh = getAvailableAffineNeighboursForAbovePredictor(pu, npu, numAffNeighLeft, neiIdx);
    if (numAffNeigh > 0)
    {
      aiNeibeInherited[neiIdx[numAffNeigh - 1]] = 1;
    }

    for (int nei = 0; nei < CHECKED_NEI_NUM; nei++)
    {
      const PredictionUnit* puNei = pu.cs->getPURestricted(neiPositions[nei], pu, pu.chType);
      if (aiNeibeInherited[nei])
      {
        continue;
      }
      if (!puNei)
      {
        continue;
      }
      if (puNei->cu->predMode != MODE_INTER)
      {
        continue;
      }
      MotionInfo mvInfo = puNei->getMotionInfo(neiPositions[nei]);
      if (!mvInfo.isInter || mvInfo.interDir <= 0 || mvInfo.interDir > 3)
      {
        continue;
      }
      posGroup2[numGroup2] = neiPositions[nei];
      npuGroup2[numGroup2++] = puNei;
    }
#else
    int numAffNeighLeft = getAvailableAffineNeighboursForLeftPredictor( pu, npu );
    int numAffNeigh = getAvailableAffineNeighboursForAbovePredictor( pu, npu, numAffNeighLeft );
#endif
    for ( int idx = 0; idx < numAffNeigh; idx++ )
    {
      // derive Mv from Neigh affine PU
      Mv cMv[2][3];
#if GDR_ENABLED
      bool    cMvSolid[2][3] = { {true, true, true}, {true, true, true} };
      MvpType cMvType[2][3];
      Position cMvPos[2][3];
#endif
      const PredictionUnit* puNeigh = npu[idx];
      pu.cu->affineType = puNeigh->cu->affineType;
      if ( puNeigh->interDir != 2 )
      {
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_0, cMv[0], cMvSolid[0], cMvType[0], cMvPos[0]);
        }
        else
        {
          xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_0, cMv[0]);
        }
#else
        xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_0, cMv[0]);
#endif
      }
      if ( slice.isInterB() )
      {
        if ( puNeigh->interDir != 1 )
        {
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_1, cMv[1], cMvSolid[1], cMvType[1], cMvPos[1]);
          }
          else
          {
            xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_1, cMv[1]);
          }
#else
          xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_1, cMv[1]);
#endif
        }
      }

#if AFFINE_MERGE_CAND_EXT
      if (xCPMVSimCheck(pu, affMrgCtx, cMv, puNeigh->interDir, puNeigh->refIdx, puNeigh->cu->affineType, puNeigh->cu->bcwIdx))
      {
        continue;
      }
#endif

      for ( int mvNum = 0; mvNum < 3; mvNum++ )
      {
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(cMv[0][mvNum],
                                                                                      puNeigh->refIdx[0]);
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(cMv[1][mvNum],
                                                                                      puNeigh->refIdx[1]);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          affMrgCtx.mvSolid[affMrgCtx.numValidMergeCand][mvNum][0] = cMvSolid[0][mvNum];
          affMrgCtx.mvSolid[affMrgCtx.numValidMergeCand][mvNum][1] = cMvSolid[0][mvNum];
        }
#endif
      }
      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = puNeigh->interDir;
      affMrgCtx.affineType[affMrgCtx.numValidMergeCand]         = puNeigh->cu->affineType;
      affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand]             = puNeigh->cu->bcwIdx;
#if ENABLE_OBMC
      affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = puNeigh->cu->obmcFlag;
#endif
#if INTER_LIC
      affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = puNeigh->cu->licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      affMrgCtx.loadLICParamFromPu(puNeigh, affMrgCtx.numValidMergeCand, allowAltModel, puNeigh->cu->licFlag);
      affMrgCtx.licInheritPara[affMrgCtx.numValidMergeCand] = false;
#endif
#endif
      if ( affMrgCtx.numValidMergeCand == mrgCandIdx )
      {
        return;
      }

      // early termination
      affMrgCtx.numValidMergeCand++;
      if ( affMrgCtx.numValidMergeCand == maxNumAffineMergeCand )
      {
        return;
      }
    }

#if GPM_EXTENSION
    for (int nIdx = 0; nIdx < numGroup2; nIdx++)
    {
      Mv cMv[2][3];
      PredictionUnit tmpPU = *npuGroup2[nIdx];
      Position       neiPos = posGroup2[nIdx];
      PredictionUnit* puNeigh = &tmpPU;

      const AffineModel nbOrgAffineType = puNeigh->cu->affineType;

      if (puNeigh->cu->geoFlag)
      {
        MotionInfo mi = puNeigh->getMotionInfo(neiPos);
        int gpmPartIdx = mi.gpmPartIdx;
        CHECK(gpmPartIdx != 0 && gpmPartIdx != 1, "Invalid gpmPartIdx");

        if (puNeigh->gpmAffFlag[gpmPartIdx])
        {
          CHECK(puNeigh->gpmPartAffType[gpmPartIdx] == AffineModel::NUM, "Invalid affine type");

          pu.cu->affineType = puNeigh->gpmPartAffType[gpmPartIdx];

          puNeigh->cu->affineType = puNeigh->gpmPartAffType[gpmPartIdx];

          tmpPU.refIdx[0] = puNeigh->gpmPartRefIdx[gpmPartIdx][0];
          tmpPU.refIdx[1] = puNeigh->gpmPartRefIdx[gpmPartIdx][1];

          if (tmpPU.refIdx[0] != -1 && tmpPU.refIdx[1] != -1)
          {
            tmpPU.interDir = 3;
            tmpPU.mvAffi[0][0] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][0];
            tmpPU.mvAffi[0][1] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][1];
            tmpPU.mvAffi[0][2] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][2];
            tmpPU.mvAffi[1][0] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][0];
            tmpPU.mvAffi[1][1] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][1];
            tmpPU.mvAffi[1][2] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][2];
          }
          else if (tmpPU.refIdx[0] != -1)
          {
            tmpPU.interDir = 1;
            tmpPU.mvAffi[0][0] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][0];
            tmpPU.mvAffi[0][1] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][1];
            tmpPU.mvAffi[0][2] = puNeigh->gpmPartmvAffi[gpmPartIdx][0][2];
            tmpPU.mvAffi[1][0].setZero();
            tmpPU.mvAffi[1][1].setZero();
            tmpPU.mvAffi[1][2].setZero();
          }
          else if (tmpPU.refIdx[1] != -1)
          {
            tmpPU.interDir = 2;
            tmpPU.mvAffi[1][0] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][0];
            tmpPU.mvAffi[1][1] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][1];
            tmpPU.mvAffi[1][2] = puNeigh->gpmPartmvAffi[gpmPartIdx][1][2];
            tmpPU.mvAffi[0][0].setZero();
            tmpPU.mvAffi[0][1].setZero();
            tmpPU.mvAffi[0][2].setZero();
          }
          else
          {
            THROW("Invaid case");
          }
        }
        else
        {
          continue;
        }
      }
      else
      {
        continue;
      }

      if (puNeigh->interDir != 2)
      {
        xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_0, cMv[0]);
      }
      if (slice.isInterB())
      {
        if (puNeigh->interDir != 1)
        {
          xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_1, cMv[1]);
        }
      }

      puNeigh->cu->affineType = nbOrgAffineType;

      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][0].setMvField(cMv[0][mvNum], puNeigh->refIdx[0]);
        affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvNum][1].setMvField(cMv[1][mvNum], puNeigh->refIdx[1]);
      }

      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = puNeigh->interDir;
      affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = pu.cu->affineType;
      affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand] = puNeigh->cu->bcwIdx;
#if INTER_LIC
      affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = puNeigh->cu->licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      affMrgCtx.loadLICParamFromPu(puNeigh, affMrgCtx.numValidMergeCand, allowAltModel, puNeigh->cu->licFlag);
      affMrgCtx.licInheritPara[affMrgCtx.numValidMergeCand] = false;
#endif
#endif
#if ENABLE_OBMC
      affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = puNeigh->cu->obmcFlag;
#endif
      if (affMrgCtx.numValidMergeCand == mrgCandIdx)
      {
        affMrgCtx.numValidMergeCand++;
        return;
      }

      // early termination
      affMrgCtx.numValidMergeCand++;
      if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
      {
        return;
      }
    }
#endif
    ///> End: inherited affine candidates
#if AFFINE_MERGE_CAND_EXT
    MotionInfo tmvpInfo;
    tmvpInfo.interDir  = 0;
    tmvpInfo.refIdx[0] = tmvpInfo.refIdx[1] = -1;
    bool isTmvpAvailable                    = false;
#endif
    ///> Start: Constructed affine candidates
    {
      MotionInfo mi[4];
      bool isAvailable[4] = { false };

      int8_t neighBcw[2] = { BCW_DEFAULT, BCW_DEFAULT };
      // control point: LT B2->B3->A2
      const Position posLT[3] = { pu.Y().topLeft().offset( -1, -1 ), pu.Y().topLeft().offset( 0, -1 ), pu.Y().topLeft().offset( -1, 0 ) };
#if GDR_ENABLED
      bool miSolid[4] = { false, false, false, false };
#endif
      for ( int i = 0; i < 3; i++ )
      {
        const Position pos = posLT[i];
        const PredictionUnit* puNeigh = cs.getPURestricted( pos, pu, pu.chType );

        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel)
#if GPM_EXTENSION
          && puNeigh->getMotionInfo(pos).isInter
#endif
          )
        {
          isAvailable[0] = true;
          mi[0]          = puNeigh->getMotionInfo(pos);
          neighBcw[0]    = puNeigh->cu->bcwIdx;
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            miSolid[0] = cs.isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
          }
#endif
          break;
        }
      }

      // control point: RT B1->B0
      const Position posRT[2] = { pu.Y().topRight().offset( 0, -1 ), pu.Y().topRight().offset( 1, -1 ) };
      for ( int i = 0; i < 2; i++ )
      {
        const Position pos = posRT[i];
        const PredictionUnit* puNeigh = cs.getPURestricted( pos, pu, pu.chType );

        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel)
#if GPM_EXTENSION
          && puNeigh->getMotionInfo(pos).isInter
#endif
          )
        {
          isAvailable[1] = true;
          mi[1]          = puNeigh->getMotionInfo(pos);
          neighBcw[1]    = puNeigh->cu->bcwIdx;
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            miSolid[1] = cs.isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
          }
#endif
          break;
        }
      }

      // control point: LB A1->A0
      const Position posLB[2] = { pu.Y().bottomLeft().offset( -1, 0 ), pu.Y().bottomLeft().offset( -1, 1 ) };
      for ( int i = 0; i < 2; i++ )
      {
        const Position pos = posLB[i];
        const PredictionUnit* puNeigh = cs.getPURestricted( pos, pu, pu.chType );

        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel)
#if GPM_EXTENSION
          && puNeigh->getMotionInfo(pos).isInter
#endif
          )
        {
          isAvailable[2] = true;
          mi[2] = puNeigh->getMotionInfo( pos );
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            miSolid[2] = cs.isClean(puNeigh->Y().topRight(), ChannelType::LUMA);
          }
#endif
          break;
        }
      }

      // control point: RB
      if ( slice.getPicHeader()->getEnableTMVPFlag() )
      {
        //>> MTK colocated-RightBottom
        // offset the pos to be sure to "point" to the same position the uiAbsPartIdx would've pointed to
        Position posRB = pu.Y().bottomRight().offset( -3, -3 );

        const PreCalcValues& pcv = *cs.pcv;
        Position posC0;
        bool C0Avail = false;

        bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
        const SubPic &curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
        if (curSubPic.getTreatedAsPicFlag())
        {
          boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
            (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
        }
        if (boundaryCond)
        {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
          int posYInCtu = posRB.y & pcv.maxCUHeightMask;
          if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
          {
            posC0 = posRB.offset(4, 4);
            C0Avail = true;
          }
        }

        Mv   cColMv;
        int  refIdx  = 0;
        bool existMV = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_0, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
            , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            );

        if (existMV)
        {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
          {
            int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
            refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
              , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
              &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
              refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
          }
#endif
          mi[3].mv[0] = cColMv;
          mi[3].refIdx[0] = refIdx;
          mi[3].interDir = 1;
          isAvailable[3] = true;
#if AFFINE_MERGE_CAND_EXT
          tmvpInfo.mv[0] = cColMv;
          tmvpInfo.refIdx[0] = refIdx;
          tmvpInfo.interDir |= 1;
          isTmvpAvailable = true;
#endif
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            bool posL0inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
            bool posL0inRefPicSolid = cs.isClean(posC0, REF_PIC_LIST_0, refIdx);

            miSolid[3] = posL0inCurPicSolid && posL0inRefPicSolid;
          }
#endif
        }

        if ( slice.isInterB() )
        {
#if JVET_Y0134_TMVP_REFPIC
          refIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
          existMV = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_1, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
              , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif
              );
          if (existMV)
          {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
            {
              int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
              refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
                , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
                &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
                refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
            }
#endif
            mi[3].mv[1] = cColMv;
            mi[3].refIdx[1] = refIdx;
            mi[3].interDir |= 2;
            isAvailable[3] = true;
#if AFFINE_MERGE_CAND_EXT
            tmvpInfo.mv[1] = cColMv;
            tmvpInfo.refIdx[1] = refIdx;
            tmvpInfo.interDir |= 2;
            isTmvpAvailable = true;
#endif
#if GDR_ENABLED
            if (isEncodeGdrClean)
            {
              bool posL1inCurPicSolid = cs.isClean(posC0, ChannelType::LUMA);
              bool posL1inRefPicSolid = cs.isClean(posC0, REF_PIC_LIST_1, refIdx);

              miSolid[3] = (mi[3].interDir & 1) ? (miSolid[3] && posL1inCurPicSolid && posL1inRefPicSolid) : (posL1inCurPicSolid && posL1inRefPicSolid);
            }
#endif
          }
        }
      }

      //-------------------  insert model  -------------------//
      int order[6] = { 0, 1, 2, 3, 4, 5 };
      int modelNum = 6;
      int model[6][4] = {
        { 0, 1, 2 },          // 0:  LT, RT, LB
        { 0, 1, 3 },          // 1:  LT, RT, RB
        { 0, 2, 3 },          // 2:  LT, LB, RB
        { 1, 2, 3 },          // 3:  RT, LB, RB
        { 0, 1 },             // 4:  LT, RT
        { 0, 2 },             // 5:  LT, LB
      };

#if GDR_ENABLED
      bool modelSolid[6] =
      {
        miSolid[0] && miSolid[1] && miSolid[2],
        miSolid[0] && miSolid[1] && miSolid[3],
        miSolid[0] && miSolid[2] && miSolid[3],
        miSolid[1] && miSolid[2] && miSolid[3],
        miSolid[0] && miSolid[1],
        miSolid[0] && miSolid[2]
      };
#endif
      int verNum[6] = { 3, 3, 3, 3, 2, 2 };
      int startIdx = pu.cs->sps->getUseAffineType() ? 0 : 4;
      for ( int idx = startIdx; idx < modelNum; idx++ )
      {
        int modelIdx = order[idx];
#if AFFINE_MERGE_CAND_EXT
        if (getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx],
                                      ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx],
                                      affMrgCtx
#if GDR_ENABLED
          , isEncodeGdrClean, modelSolid
#endif
        
        ))
        {
          if (affMrgCtx.numValidMergeCand == mrgCandIdx)
          {
            affMrgCtx.numValidMergeCand++;
            return;
          }
          affMrgCtx.numValidMergeCand++;
          if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
          {
            return;
          }
        }
        if (idx == startIdx)
        {
          if (addSpatialAffineMergeHMVPCand(pu, affMrgCtx, pu.cs->motionLut.lutAff, 0, npuGroup2, posGroup2, numGroup2,
                                            mrgCandIdx))
          {
            return;
          }

          if (addOneInheritedHMVPAffineMergeCand(pu, affMrgCtx, pu.cs->motionLut.lutAffInherit, 0))
          {
            if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
            {
              affMrgCtx.numValidMergeCand++;
              return;
            }

            affMrgCtx.numValidMergeCand++;

            // early termination
            if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
#else
#if GDR_ENABLED
        getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affMrgCtx, isEncodeGdrClean, modelSolid);
#else
        getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affMrgCtx);
#endif
        if ( affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx )
        {
          return;
        }

        // early termination
        if ( affMrgCtx.numValidMergeCand == maxNumAffineMergeCand )
        {
          return;
        }
#endif
#if AFFINE_MERGE_CAND_EXT
        if (idx == startIdx)
        {
          int numNonAdjAffNb = getNonAdjAvailableAffineNeighboursByDistance(pu, npu, numAffNeigh, -1);
          if (numNonAdjAffNb > 0)
          {
            std::vector<RMVFInfo> mvpInfoVec[NUM_REF_PIC_LIST_01][MAX_NUM_REF];
            collectNeiMotionInfo(mvpInfoVec, pu);
            for (int i = 0; i < numNonAdjAffNb; i++)
            {
              getRMVFAffineGuideCand(pu, *npu[i], affMrgCtx, mvpInfoVec, -1);
              // early termination
              if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
              {
                return;
              }
            }
          }
        }
        if (!((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag()))
        {
          if (idx == startIdx)
          {
            getNonAdjCstMergeCand(pu, affMrgCtx, mrgCandIdx);
            if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
            {
              return;
            }

            if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
#endif
      }

#if AFFINE_MERGE_CAND_EXT
      if ((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag())
      {
        getNonAdjCstMergeCand(pu, affMrgCtx, mrgCandIdx);
        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
#endif
    }

#if CMVP
    if (slice.getPicHeader()->getEnableTMVPFlag() && affMrgCtx.numValidMergeCand < maxNumAffineMergeCand)
    {
      for (int chainedList = 0; chainedList < NUM_REF_PIC_LIST_01; chainedList++)
      {
        getChainedCstMergeCand(pu, affMrgCtx, chainedList, mrgCandIdx);

        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
#endif
    ///> End: Constructed affine candidates

#if AFFINE_MERGE_CAND_EXT
    if (isTmvpAvailable)
    {
      Position posRB = pu.Y().bottomRight().offset(3, 3);
      if (addOneAffineMergeHMVPCand(pu, affMrgCtx
#if JVET_Z0118_GDR
                                    ,
                                    (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0
#else
                                    ,
                                    pu.cs->motionLut.lutAff
#endif
                                    ,
                                    0, tmvpInfo, posRB, BCW_DEFAULT
#if INTER_LIC
                                    ,
                                    false
#endif
                                    ))
      {
        if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
        {
          affMrgCtx.numValidMergeCand++;
          return;
        }

        affMrgCtx.numValidMergeCand++;

        // early termination
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
    for (int iAffListIdx = 1; iAffListIdx < MAX_NUM_AFF_HMVP_CANDS; iAffListIdx++)
    {
#if JVET_Z0118_GDR
      if (addSpatialAffineMergeHMVPCand(pu, affMrgCtx, (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0,
                                        iAffListIdx, npuGroup2, posGroup2, numGroup2, mrgCandIdx))
#else
      if (addSpatialAffineMergeHMVPCand(pu, affMrgCtx, pu.cs->motionLut.lutAff, iAffListIdx, npuGroup2, posGroup2,
                                        numGroup2, mrgCandIdx))
#endif
      {
        return;
      }
      if (isTmvpAvailable)
      {
        Position posRB = pu.Y().bottomRight().offset(3, 3);
        if (addOneAffineMergeHMVPCand(pu, affMrgCtx
#if JVET_Z0118_GDR
                                      ,
                                      (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0
#else
                                      ,
                                      pu.cs->motionLut.lutAff
#endif
                                      ,
                                      iAffListIdx, tmvpInfo, posRB, BCW_DEFAULT
#if INTER_LIC
                                      ,
                                      false
#endif
                                      ))
        {
          if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
          {
            affMrgCtx.numValidMergeCand++;
            return;
          }

          affMrgCtx.numValidMergeCand++;

          // early termination
          if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
          {
            return;
          }
        }
      }
    }

    for (int iAffListIdx = 1; iAffListIdx < MAX_NUM_AFF_INHERIT_HMVP_CANDS; iAffListIdx++)
    {
      if (addOneInheritedHMVPAffineMergeCand(pu, affMrgCtx, pu.cs->motionLut.lutAffInherit, iAffListIdx))
      {
        if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
        {
          affMrgCtx.numValidMergeCand++;
          return;
        }

        affMrgCtx.numValidMergeCand++;

        // early termination
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
    const int MAX_PAIRWISE_NUM                     = 9;
    const int preDefinedPairs[MAX_PAIRWISE_NUM][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 }, { 0, 3 }, { 1, 3 },
                                                       { 2, 3 }, { 0, 4 }, { 1, 4 }, { 2, 4 } };
#if JVET_AL0160_SBSMVP
    int iATMVPoffset = 0;
    for (int index = 0; index < affMrgCtx.numValidMergeCand; index++)
    {
      if (affMrgCtx.mergeType[index] == MergeType::SUBPU_ATMVP)
      {
        iATMVPoffset++;
      }
    }
#else
    int iATMVPoffset = affMrgCtx.mergeType[0] == MergeType::SUBPU_ATMVP ? 1 : 0;
#endif
    int currSize = affMrgCtx.numValidMergeCand;
    for (int pairIdx = 0; pairIdx < MAX_PAIRWISE_NUM; pairIdx++)
    {
      int idx0 = preDefinedPairs[pairIdx][0] + iATMVPoffset;
      int idx1 = preDefinedPairs[pairIdx][1] + iATMVPoffset;

      CHECK(affMrgCtx.mergeType[idx0] == MergeType::SUBPU_ATMVP || affMrgCtx.mergeType[idx1] == MergeType::SUBPU_ATMVP,
            "Invalid Index");

      if (idx0 >= currSize || idx1 >= currSize)
      {
        break;
      }
      if ((affMrgCtx.interDirNeighbours[idx0] & affMrgCtx.interDirNeighbours[idx1]) == 0)
      {
        continue;
      }

      affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] = 0;

      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][0].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][0][1].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][1][1].setMvField(Mv(), -1);
      affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][2][1].setMvField(Mv(), -1);

      affMrgCtx.bcwIdx[affMrgCtx.numValidMergeCand] = BCW_DEFAULT;

#if INTER_LIC
      affMrgCtx.licFlags[affMrgCtx.numValidMergeCand] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      affMrgCtx.setDefaultLICParamToCtx(affMrgCtx.numValidMergeCand);
#endif
#if JVET_AG0276_NLIC
      affMrgCtx.altLMFlag[affMrgCtx.numValidMergeCand] = false;
      affMrgCtx.altLMParaNeighbours[affMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#if ENABLE_OBMC
      affMrgCtx.obmcFlags[affMrgCtx.numValidMergeCand] = true;
#endif

      affMrgCtx.affineType[affMrgCtx.numValidMergeCand] = AffineModel::_6_PARAMS;

      int numCPMVs = 3;

      if (affMrgCtx.mvFieldNeighbours[idx0][0][0].refIdx != -1
          && affMrgCtx.mvFieldNeighbours[idx1][0][0].refIdx == affMrgCtx.mvFieldNeighbours[idx0][0][0].refIdx)
      {
        affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 1;

        for (int mvIdx = 0; mvIdx < numCPMVs; mvIdx++)
        {
          Mv avgMv = affMrgCtx.mvFieldNeighbours[idx0][mvIdx][0].mv;
          avgMv += affMrgCtx.mvFieldNeighbours[idx1][mvIdx][0].mv;

          avgMv >>= 1;

          affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvIdx][0].setMvField(
            avgMv, affMrgCtx.mvFieldNeighbours[idx0][0][0].refIdx);
        }
      }
      if (affMrgCtx.mvFieldNeighbours[idx0][0][1].refIdx != -1
          && affMrgCtx.mvFieldNeighbours[idx1][0][1].refIdx == affMrgCtx.mvFieldNeighbours[idx0][0][1].refIdx)
      {
        affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] |= 2;

        for (int mvIdx = 0; mvIdx < numCPMVs; mvIdx++)
        {
          Mv avgMv = affMrgCtx.mvFieldNeighbours[idx0][mvIdx][1].mv;
          avgMv += affMrgCtx.mvFieldNeighbours[idx1][mvIdx][1].mv;
          avgMv >>= 1;
          affMrgCtx.mvFieldNeighbours[affMrgCtx.numValidMergeCand][mvIdx][1].setMvField(
            avgMv, affMrgCtx.mvFieldNeighbours[idx0][0][1].refIdx);
        }
      }

      if (affMrgCtx.interDirNeighbours[affMrgCtx.numValidMergeCand] == 0)
      {
        continue;
      }
      if (checkLastAffineMergeCandRedundancy(pu, affMrgCtx))
      {
        if (affMrgCtx.numValidMergeCand == mrgCandIdx)   // for decoder
        {
          affMrgCtx.numValidMergeCand++;
          return;
        }

        affMrgCtx.numValidMergeCand++;

        // early termination
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }
#endif
  }

  ///> zero padding
  int cnt = affMrgCtx.numValidMergeCand;
#if SKIP_ZERO_PAD_CAND
  affMrgCtx.numCandToTestEnc = cnt;
#endif
  if ( cnt < maxNumAffineMergeCand )
  {
    for ( int mvNum = 0; mvNum < 3; mvNum++ )
    {
      affMrgCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(Mv(0, 0), 0);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        affMrgCtx.mvSolid[cnt][mvNum][0] = true;
      }
#endif
    }
    affMrgCtx.interDirNeighbours[cnt] = 1;

    if ( slice.isInterB() )
    {
      for ( int mvNum = 0; mvNum < 3; mvNum++ )
      {
        affMrgCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(Mv(0, 0), 0);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          affMrgCtx.mvSolid[cnt][mvNum][1] = true;
        }
#endif
      }
      affMrgCtx.interDirNeighbours[cnt] = 3;
    }
    affMrgCtx.affineType[cnt] = AffineModel::_4_PARAMS;
#if INTER_LIC
    affMrgCtx.licFlags[cnt] = false;
#if JVET_AG0276_NLIC
    affMrgCtx.altLMFlag[cnt] = false;
    affMrgCtx.altLMParaNeighbours[cnt].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
    affMrgCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
    if ( cnt == mrgCandIdx )
    {
      return;
    }
    cnt++;
    affMrgCtx.numValidMergeCand++;
  }
}

void PU::setAllAffineMvField(PredictionUnit &pu, std::array<MvField[2], AFFINE_MAX_NUM_CP> &mvField,
                             RefPicList eRefList)
{
  // Set Mv
  std::array<Mv, AFFINE_MAX_NUM_CP> mv;

  for (int i = 0; i < mv.size(); i++)
  {
    mv[i] = mvField[i][eRefList].mv;
  }
  setAllAffineMv( pu, mv[0], mv[1], mv[2], eRefList );

  // Set RefIdx
  CHECK(mvField[0][eRefList].refIdx != mvField[1][eRefList].refIdx
          || mvField[0][eRefList].refIdx != mvField[2][eRefList].refIdx,
        "Affine mv corners don't have the same refIdx.");
  pu.refIdx[eRefList] = mvField[0][eRefList].refIdx;
}

#if AFFINE_MMVD
uint8_t PU::getMergeIdxFromAfMmvdBaseIdx(const AffineMergeCtx& affMrgCtx, uint16_t afMmvdBaseIdx)
{
  uint8_t mergeIdx = (uint8_t)afMmvdBaseIdx;
#if SKIP_ZERO_PAD_CAND
  for (int i = 0; i < affMrgCtx.numCandToTestEnc; i++)
#else
  for (int i = 0; i < affMrgCtx.numValidMergeCand; i++)
#endif
  {
    if (affMrgCtx.mergeType[i] != MergeType::DEFAULT_N)
    {
      ++mergeIdx;
    }
    else
    {
      break;
    }
  }

  return mergeIdx;
}

void PU::getAfMmvdMvf(const PredictionUnit& pu, const AffineMergeCtx& affineMergeCtx, std::array<MvField[2], AFFINE_MAX_NUM_CP>& mvfMmvd, const uint16_t afMmvdBase, const uint16_t offsetStep, const uint16_t offsetDir)
{
  CHECK(!pu.cu->affine, "Affine flag is not on for Affine MMVD mode!");
  CHECK(affineMergeCtx.mergeType[afMmvdBase] != MergeType::DEFAULT_N, "AFF_MMVD base candidate type is not regular Affine!");

  static const int32_t refMvdCands[AF_MMVD_STEP_NUM] = { 1, 2, 4, 8, 16 };
  const int32_t iPicSize = pu.cu->slice->getPic()->lumaSize().area();
  const int32_t mvShift = iPicSize < 921600 ? 0 : (iPicSize < 4096000 ? 2 : MV_FRACTIONAL_BITS_INTERNAL - 1); // 921600 = 1280x720, 4096000 = 2560x1600
  int step = refMvdCands[offsetStep] << mvShift;
  AffineModel affineType = affineMergeCtx.affineType[afMmvdBase];

  uint8_t interDir = affineMergeCtx.interDirNeighbours[afMmvdBase];
  int8_t refIdxL0 = affineMergeCtx.mvFieldNeighbours[afMmvdBase][0][REF_PIC_LIST_0].refIdx;
  int8_t refIdxL1 = affineMergeCtx.mvFieldNeighbours[afMmvdBase][0][REF_PIC_LIST_1].refIdx;

  Mv baseMv[2][3];
  for (int i = 0; i < 3; i++)
  {
    baseMv[0][i] = affineMergeCtx.mvFieldNeighbours[afMmvdBase][i][REF_PIC_LIST_0].mv;
    baseMv[1][i] = affineMergeCtx.mvFieldNeighbours[afMmvdBase][i][REF_PIC_LIST_1].mv;
    mvfMmvd[i][0].refIdx = refIdxL0;
    mvfMmvd[i][1].refIdx = refIdxL1;
    mvfMmvd[i][0].mv = Mv();
    mvfMmvd[i][1].mv = Mv();
  }

  int magY = (offsetDir >> 1) & 0x1;
  int sign = (offsetDir & 0x1) ? -1 : 1;
  int offsetX = (1 - magY) * sign * step;
  int offsetY = (magY)*sign * step;
  Mv offsetMv(offsetX, offsetY);

  int numCp = (affineType == AffineModel::_4_PARAMS) ? 2 : 3;
  for (int cpIdx = 0; cpIdx < numCp; cpIdx++)
  {
    if (interDir == 1)
    {
      mvfMmvd[cpIdx][0].mv = baseMv[0][cpIdx] + offsetMv;
    }
    else if (interDir == 2)
    {
      mvfMmvd[cpIdx][1].mv = baseMv[1][cpIdx] + offsetMv;
    }
    else if (interDir == 3)
    {
      int poc_cur = pu.cu->slice->getPOC();
      int poc_l0 = pu.cu->slice->getRefPOC(REF_PIC_LIST_0, refIdxL0);
      int poc_l1 = pu.cu->slice->getRefPOC(REF_PIC_LIST_1, refIdxL1);

      int distL0 = poc_l0 - poc_cur;
      int distL1 = poc_l1 - poc_cur;
      mvfMmvd[cpIdx][0].mv = baseMv[0][cpIdx] + offsetMv;
      mvfMmvd[cpIdx][1].mv = distL0 * distL1 < 0 ? baseMv[1][cpIdx] - offsetMv : baseMv[1][cpIdx] + offsetMv;
    }
  }
}
#endif

void PU::setAllAffineMv(PredictionUnit& pu, Mv affLT, Mv affRT, Mv affLB, RefPicList eRefList, bool clipCPMVs)
{
  int width  = pu.Y().width;
  int shift = MAX_CU_DEPTH;
  if (clipCPMVs)
  {
    affLT.foldToStorageBitDepth();
    affRT.foldToStorageBitDepth();
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      affLB.foldToStorageBitDepth();
    }
  }
  int deltaMvHorX, deltaMvHorY, deltaMvVerX, deltaMvVerY;
  deltaMvHorX = (affRT - affLT).getHor() * (1 << (shift - floorLog2(width)));
  deltaMvHorY = (affRT - affLT).getVer() * (1 << (shift - floorLog2(width)));
  int height = pu.Y().height;
  if (pu.cu->affineType == AffineModel::_6_PARAMS)
  {
    deltaMvVerX = (affLB - affLT).getHor() * (1 << (shift - floorLog2(height)));
    deltaMvVerY = (affLB - affLT).getVer() * (1 << (shift - floorLog2(height)));
  }
  else
  {
    deltaMvVerX = -deltaMvHorY;
    deltaMvVerY = deltaMvHorX;
  }

  const int mvScaleHor = affLT.getHor() * (1 << shift);
  const int mvScaleVer = affLT.getVer() * (1 << shift);

  int       blockWidth  = AFFINE_SUBBLOCK_SIZE;
  int       blockHeight = AFFINE_SUBBLOCK_SIZE;
  const int halfBW = blockWidth >> 1;
  const int halfBH = blockHeight >> 1;

  MotionBuf mb = pu.getMotionBuf();
  int mvScaleTmpHor, mvScaleTmpVer;
  const bool subblkMVSpreadOverLimit = InterPrediction::isSubblockVectorSpreadOverLimit( deltaMvHorX, deltaMvHorY, deltaMvVerX, deltaMvVerY, pu.interDir );

  for ( int h = 0; h < pu.Y().height; h += blockHeight )
  {
    for ( int w = 0; w < pu.Y().width; w += blockWidth )
    {
      if ( !subblkMVSpreadOverLimit )
      {
        mvScaleTmpHor = mvScaleHor + deltaMvHorX * (halfBW + w) + deltaMvVerX * (halfBH + h);
        mvScaleTmpVer = mvScaleVer + deltaMvHorY * (halfBW + w) + deltaMvVerY * (halfBH + h);
      }
      else
      {
        mvScaleTmpHor = mvScaleHor + deltaMvHorX * ( pu.Y().width >> 1 ) + deltaMvVerX * ( pu.Y().height >> 1 );
        mvScaleTmpVer = mvScaleVer + deltaMvHorY * ( pu.Y().width >> 1 ) + deltaMvVerY * ( pu.Y().height >> 1 );
      }
      Mv curMv(mvScaleTmpHor, mvScaleTmpVer);
      curMv >>= shift;
      curMv.clipToStorageBitDepth();

      for ( int y = (h >> MIN_CU_LOG2); y < ((h + blockHeight) >> MIN_CU_LOG2); y++ )
      {
        for ( int x = (w >> MIN_CU_LOG2); x < ((w + blockWidth) >> MIN_CU_LOG2); x++ )
        {
          mb.at(x, y).mv[eRefList] = curMv;
        }
      }
    }
  }

  pu.mvAffi[eRefList][0] = affLT;
  pu.mvAffi[eRefList][1] = affRT;
  pu.mvAffi[eRefList][2] = affLB;
}
#if MULTI_PASS_DMVR_EXTENSION
void PU::setAffineBdofRefinedMotion(PredictionUnit &pu, Mv* mvBufCommonAffineBDOF)
{
  MotionBuf mb = pu.getMotionBuf();
  const int affineSubPuIdxInc = AFFINE_SUBPU_STRIDE - (pu.lwidth() >> AFFINE_SUBPU_DIM_LOG2);
  int affineSubPuIdx = 0;
  for ( int h = 0; h < pu.Y().height; h += AFFINE_SUBPU_DIM )
  {
    for ( int w = 0; w < pu.Y().width; w += AFFINE_SUBPU_DIM )
    {
      for ( int y = (h >> MIN_CU_LOG2); y < ((h + AFFINE_SUBPU_DIM) >> MIN_CU_LOG2); y++ )
      {
        for ( int x = (w >> MIN_CU_LOG2); x < ((w + AFFINE_SUBPU_DIM) >> MIN_CU_LOG2); x++ )
        {
          mb.at(x, y).mv[0] += mvBufCommonAffineBDOF[affineSubPuIdx];
          mb.at(x, y).mv[1] -= mvBufCommonAffineBDOF[affineSubPuIdx];
        }
      }
      affineSubPuIdx++;
    }
    affineSubPuIdx += affineSubPuIdxInc;
  }
}
bool PU::checkDoAffineBdofRefine(const PredictionUnit &pu)
{
  if (!pu.cs->sps->getBDOFEnabledFlag() || pu.cs->picHeader->getBdofDisabledFlag())
  {
    return false;
  }
#if INTER_LIC
  if (pu.affineOppositeLic)
  {
    return false;
  }
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (pu.mergeType == MergeType::SUBPU_ATMVP || pu.amvpSbTmvpFlag)
#else
  if (pu.mergeType == MergeType::SUBPU_ATMVP)
#endif
  {
    return true;
  }
  if (pu.mergeFlag == false || pu.cu->affine == false || pu.cu->bcwIdx != BCW_DEFAULT || pu.interDir != 3
#if INTER_LIC
    || pu.cu->licFlag == true
#endif
    )
  {
    return false;
  }
#if AFFINE_MMVD
  if (pu.afMmvdFlag)
  {
    return false;
  }
#endif
#if JVET_AG0276_NLIC && !INTER_LIC
  if (pu.cu->altLMFlag)
  {
    return false;
  }
#endif
  const WPScalingParam *wp0 = pu.cu->slice->getWpScaling( REF_PIC_LIST_0, pu.refIdx[0] );
  const WPScalingParam *wp1 = pu.cu->slice->getWpScaling( REF_PIC_LIST_1, pu.refIdx[1] );
  const bool isResamplingPossible = pu.cs->sps->getRprEnabledFlag();
  const bool ref0IsScaled = pu.refIdx[0] < 0 || pu.refIdx[0] >= MAX_NUM_REF
    ? false
    : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_0, pu.refIdx[0] )->isRefScaled( pu.cs->sps, pu.cs->pps );
  const bool ref1IsScaled = pu.refIdx[1] < 0 || pu.refIdx[1] >= MAX_NUM_REF
    ? false
    : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_1, pu.refIdx[1] )->isRefScaled( pu.cs->sps, pu.cs->pps );
  if (WPScalingParam::isWeighted( wp0 ) || WPScalingParam::isWeighted( wp1 ) || ref0IsScaled || ref1IsScaled)
  {
    return false;
  }
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  if (pu.affBMMergeFlag)
  {
    return true;
  }
#endif
#if JVET_AJ0097_BDOF_LDB
  bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag;
  return (pu.cu->slice->getPairEqualPocDist(pu.refIdx[0], pu.refIdx[1]) == true || bioLDB);
#else
  return (pu.cu->slice->getPairEqualPocDist(pu.refIdx[0], pu.refIdx[1]) == true);
#endif
}
#endif

#if JVET_AG0098_AMVP_WITH_SBTMVP
void PU::clipColPos(int& posX, int& posY, const PredictionUnit& pu)
#else
void clipColPos(int& posX, int& posY, const PredictionUnit& pu)
#endif
{
  Position puPos = pu.lumaPos();
#if JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
  int horMax = (int)pu.cs->pps->getPicWidthInLumaSamples() - 1;
  int horMin = 0;

  const SubPic& curSubPic = pu.cu->slice->getPPS()->getSubPicFromPos(puPos);
  if (curSubPic.getTreatedAsPicFlag())
  {
    horMax = (int)curSubPic.getSubPicRight();
    horMin = (int)curSubPic.getSubPicLeft();
  }

  int verMax = (int)pu.cs->pps->getPicHeightInLumaSamples() - 1;
  int verMin = 0;
#else
  int log2CtuSize = floorLog2(pu.cs->sps->getCTUSize());
  int ctuX = ((puPos.x >> log2CtuSize) << log2CtuSize);
  int ctuY = ((puPos.y >> log2CtuSize) << log2CtuSize);
  int horMax;
  const SubPic &curSubPic = pu.cu->slice->getPPS()->getSubPicFromPos(puPos);
  if (curSubPic.getTreatedAsPicFlag())
  {
    horMax = std::min((int)curSubPic.getSubPicRight(), ctuX + (int)pu.cs->sps->getCTUSize() + 3);
  }
  else
  {
    horMax = std::min((int)pu.cs->pps->getPicWidthInLumaSamples() - 1, ctuX + (int)pu.cs->sps->getCTUSize() + 3);
  }
  int horMin = std::max((int)0, ctuX);
  int verMax = std::min( (int)pu.cs->pps->getPicHeightInLumaSamples() - 1, ctuY + (int)pu.cs->sps->getCTUSize() - 1 );
  int verMin = std::max((int)0, ctuY);
#endif
  posX = std::min(horMax, std::max(horMin, posX));
  posY = std::min(verMax, std::max(verMin, posY));
}

#if JVET_AG0098_AMVP_WITH_SBTMVP
void PU::getAmvpSbTmvp(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    PredictionUnit& pu, MergeCtx& mrgCtx, const Mv mvShift)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  const Slice& slice = *pu.cs->slice;
  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask = ~(scale - 1);
  const RefPicList colRefList = RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0);
  const Picture* pColPic = slice.getRefPic(colRefList, slice.getColRefIdx())->unscaledPic;

  Position puPos = pu.lumaPos();
  Size puSize = pu.lumaSize();
  Mv intMvShift = mvShift;
  intMvShift.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);

  // get CU center tmvp
  Position centerPos;
  centerPos.x = puPos.x + (puSize.width >> 1) + intMvShift.hor;
  centerPos.y = puPos.y + (puSize.height >> 1) + intMvShift.ver;
  clipColPos(centerPos.x, centerPos.y, pu);
  scalePositionInRef(pu, pu.cs->sps, pu.cs->pps, colRefList, slice.getColRefIdx(), centerPos);
  centerPos = Position{ PosType(centerPos.x & mask), PosType(centerPos.y & mask) };
  const MotionInfo& mi = pColPic->cs->getMotionInfo(centerPos);
  Mv cColMv;
  int refIdx = 0;
  MotionInfo centerMi;
  centerMi.isInter = true;
  centerMi.sliceIdx = slice.getIndependentSliceIdx();
  centerMi.isIBCmot = false;
  if (mi.isInter && mi.isIBCmot == false)
  {
    bool tmvpFound = false;
    for (unsigned currRefListId = 0; currRefListId < (slice.isInterB() ? 2 : 1); currRefListId++)
    {
      RefPicList  currRefPicList = RefPicList(currRefListId);
      refIdx = 0;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
      if (getColocatedMVP(pu, currRefPicList, centerPos, cColMv, refIdx, true
#if JVET_Y0134_TMVP_REFPIC
          , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          ))
      {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(true/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
            , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
            &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
            refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
        }
#endif
        centerMi.interDir |= (1 << currRefListId);
        centerMi.mv[currRefPicList] = cColMv;
        centerMi.refIdx[currRefPicList] = refIdx;
        tmvpFound = true;
      }
    }

    if (!tmvpFound)
    {
      centerMi.interDir = colRefList == REF_PIC_LIST_0 ? 1 : 2;
      centerMi.mv[colRefList] = mvShift;
      centerMi.mv[1 - colRefList] = Mv(0, 0);
      centerMi.refIdx[colRefList] = 0;
      centerMi.refIdx[1 - colRefList] = NOT_VALID;
    }
  }
  else
  {
    centerMi.interDir = colRefList == REF_PIC_LIST_0 ? 1 : 2;
    centerMi.mv[colRefList] = mvShift;
    centerMi.mv[1 - colRefList] = Mv(0, 0);
    centerMi.refIdx[colRefList] = 0;
    centerMi.refIdx[1 - colRefList] = NOT_VALID;
  }

  int numPartLine = std::max(puSize.width >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int numPartCol = std::max(puSize.height >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int puHeight = numPartCol == 1 ? puSize.height : 1 << ATMVP_SUB_BLOCK_SIZE;
  int puWidth = numPartLine == 1 ? puSize.width : 1 << ATMVP_SUB_BLOCK_SIZE;
  int xOff = (puWidth >> 1) + intMvShift.hor;
  int yOff = (puHeight >> 1) + intMvShift.ver;
  MotionBuf& mb = mrgCtx.subPuMvpMiBuf;
  for (int y = puPos.y; y < puPos.y + puSize.height; y += puHeight)
  {
    for (int x = puPos.x; x < puPos.x + puSize.width; x += puWidth)
    {
      Position colPos{ x + xOff, y + yOff };
      clipColPos(colPos.x, colPos.y, pu);
      colPos = Position{ PosType(colPos.x & mask), PosType(colPos.y & mask) };
      scalePositionInRef(pu, pu.cs->sps, pu.cs->pps, colRefList, slice.getColRefIdx(), colPos);
      const MotionInfo& colMi = pColPic->cs->getMotionInfo(colPos);

      MotionInfo mi;

      if (colMi.isInter && colMi.isIBCmot == false)
      {
        mi.isInter = true;
        mi.sliceIdx = slice.getIndependentSliceIdx();
        mi.isIBCmot = false;

        bool tmvpFound = false;
        for (unsigned currRefListId = 0; currRefListId < (slice.isInterB() ? 2 : 1); currRefListId++)
        {
          RefPicList currRefPicList = RefPicList(currRefListId);
          refIdx = 0;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
          if (getColocatedMVP(pu, currRefPicList, colPos, cColMv, refIdx, true
#if JVET_Y0134_TMVP_REFPIC
              , false
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif
              ))
          {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
            {
              int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
              refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(true/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
                , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
                &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
                refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
            }
#endif
            mi.refIdx[currRefListId] = refIdx;
            mi.mv[currRefListId] = cColMv;
            tmvpFound = true;
          }
          }
        if (tmvpFound)
        {
          mi.interDir = (mi.refIdx[0] != -1 ? 1 : 0) + (mi.refIdx[1] != -1 ? 2 : 0);
        }
        else
        {
          mi = centerMi;
        }
        }
      else
      {
        mi = centerMi;
      }
      mb.subBuf(g_miScaling.scale(Position{ x, y } - pu.lumaPos()), g_miScaling.scale(Size(puWidth, puHeight))).fill(mi);
      }
    }
}
#endif

bool PU::getInterMergeSubPuMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred, RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams,
#endif
    const PredictionUnit &pu, MergeCtx &mrgCtx, const int count, int mmvdList)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  int idxSbTmvpParams = 0;//isRefined ? (COLIDX_MAP[sbTmvpType][6]) : (COLIDX_MAP[sbTmvpType][((subIdx << 1) + col) * 3 + fixRefIdx]);
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpValid = false;
#endif
  const Slice   &slice = *pu.cs->slice;
  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask = ~(scale - 1);

  const Picture *pColPic = slice.getRefPic(RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0), slice.getColRefIdx());

  if (pColPic->isRefScaled(pu.cs->sps, pu.cs->pps))
  {
    return false;
  }

  Mv cTMv;

#if GDR_ENABLED
  const CodingStructure& cs = *pu.cs;
  const bool             isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
  bool isSubPuSolid[2] = { true, true };
#endif
  if ( count )
  {
    if ((mrgCtx.interDirNeighbours[0] & (1 << REF_PIC_LIST_0))
        && slice.getRefPOC(REF_PIC_LIST_0, mrgCtx.mvFieldNeighbours[0][REF_PIC_LIST_0].refIdx) == pColPic->getPOC())
    {
      cTMv = mrgCtx.mvFieldNeighbours[0][REF_PIC_LIST_0].mv;
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        isSubPuSolid[REF_PIC_LIST_0] = mrgCtx.mvSolid[0][REF_PIC_LIST_0];
      }
#endif
    }
    else if (slice.isInterB() && (mrgCtx.interDirNeighbours[0] & (1 << REF_PIC_LIST_1))
             && slice.getRefPOC(REF_PIC_LIST_1, mrgCtx.mvFieldNeighbours[0][REF_PIC_LIST_1].refIdx) == pColPic->getPOC())
    {
      cTMv = mrgCtx.mvFieldNeighbours[0][REF_PIC_LIST_1].mv;
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        isSubPuSolid[REF_PIC_LIST_1] = mrgCtx.mvSolid[0][REF_PIC_LIST_1];
      }
#endif
    }
  }
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  const int refineTmvpCountL0 = (count << 1), refineTmvpCountL1 = refineTmvpCountL0 + 1;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpValid = true;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpCol = 0;//col;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpFixRefIdx = 0;//fixRefIdx;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpIsRefined = false;//isRefined;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpSbTmvpType = 0;//sbTmvpType;
  refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpSubIdx = 0;//subIdx;
  mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL0] = REF_PIC_LIST_X;
  mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL1] = REF_PIC_LIST_X;
#endif

  ///////////////////////////////////////////////////////////////////////
  ////////          GET Initial Temporal Vector                  ////////
  ///////////////////////////////////////////////////////////////////////

  Mv cTempVector = cTMv;

  // compute the location of the current PU
  Position puPos = pu.lumaPos();
  Size puSize = pu.lumaSize();
  int numPartLine = std::max(puSize.width >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int numPartCol = std::max(puSize.height >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int puHeight = numPartCol == 1 ? puSize.height : 1 << ATMVP_SUB_BLOCK_SIZE;
  int puWidth = numPartLine == 1 ? puSize.width : 1 << ATMVP_SUB_BLOCK_SIZE;

  Mv cColMv;
  int refIdx = 0;
  // use coldir.
  const bool isBSlice = slice.isInterB();

  Position centerPos;

  bool found = false;
  cTempVector = cTMv;

  cTempVector.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
  int tempX = cTempVector.getHor();
  int tempY = cTempVector.getVer();

  centerPos.x = puPos.x + (puSize.width >> 1) + tempX;
  centerPos.y = puPos.y + (puSize.height >> 1) + tempY;

  clipColPos(centerPos.x, centerPos.y, pu);

  centerPos = Position{ PosType(centerPos.x & mask), PosType(centerPos.y & mask) };

  // derivation of center motion parameters from the collocated CU
  const MotionInfo &mi = pColPic->cs->getMotionInfo(centerPos);

  if (mi.isInter && mi.isIBCmot == false)
  {
    mrgCtx.interDirNeighbours[count] = 0;

    for (unsigned currRefListId = 0; currRefListId < (isBSlice ? 2 : 1); currRefListId++)
    {
      RefPicList  currRefPicList = RefPicList(currRefListId);

#if JVET_Y0134_TMVP_REFPIC
      refIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
      refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
      if (getColocatedMVP(pu, currRefPicList, centerPos, cColMv, refIdx, true
#if JVET_Y0134_TMVP_REFPIC
          , true/*adaptiveRefPic*/
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          , &refineTmvpFirstPassParams
#endif
          ))
      {
        // set as default, for further motion vector field spanning
#if JVET_Y0134_TMVP_REFPIC
        mrgCtx.mvFieldNeighbours[count][currRefListId].setMvField(cColMv, refIdx);
#else
        mrgCtx.mvFieldNeighbours[count][currRefListId].setMvField(cColMv, 0);
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        int refineTmvpCount = refineTmvpCountL0 + currRefListId;
        if (refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
        {
          mrgCtx.refineTmvpParams.refineTmvpRefList     [refineTmvpCount] = currRefPicList;
          mrgCtx.refineTmvpParams.refineTmvpTargetRefIdx[refineTmvpCount] = TMVP_REFINE_OFF_SET_TARGET_REF_IDX - refIdx;
          mrgCtx.refineTmvpParams.refineTmvpPosition [refineTmvpCount][0] = centerPos.x;
          mrgCtx.refineTmvpParams.refineTmvpPosition [refineTmvpCount][1] = centerPos.y;
          mrgCtx.refineTmvpParams.refineTmvpColRefPicList   [refineTmvpCount] = refineTmvpFirstPassParams.refineTmvpColRefPicList;
          mrgCtx.refineTmvpParams.refineTmvpColRefPOC       [refineTmvpCount] = refineTmvpFirstPassParams.refineTmvpColRefPOC;
          mrgCtx.refineTmvpParams.refineTmvpMiPtr           [refineTmvpCount] = refineTmvpFirstPassParams.refineTmvpMiPtr;
        }
#endif
        mrgCtx.interDirNeighbours[count] |= (1 << currRefListId);
#if GDR_ENABLED
        if (isEncodeGdrClean)
        {
          mrgCtx.mvSolid[count][currRefListId] = cs.isClean(centerPos, currRefPicList, refIdx);
        }
#endif
        mrgCtx.bcwIdx[count] = BCW_DEFAULT;
        found = true;
      }
      else
      {
        mrgCtx.mvFieldNeighbours[count][currRefListId].setMvField(Mv(), NOT_VALID);
        mrgCtx.interDirNeighbours[count] &= ~(1 << currRefListId);
      }
    }
  }

  if (!found)
  {
    return false;
  }
  if (mmvdList != 1)
  {
    int xOff = (puWidth >> 1) + tempX;
    int yOff = (puHeight >> 1) + tempY;

    MotionBuf &mb = mrgCtx.subPuMvpMiBuf;

    const bool isBiPred = isBipredRestriction(pu);
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    int refineTmvpSbTmvpSubParamsIdx = idxSbTmvpParams * (puSize.area() >> 4);
#endif
    for (int y = puPos.y; y < puPos.y + puSize.height; y += puHeight)
    {
      for (int x = puPos.x; x < puPos.x + puSize.width; x += puWidth)
      {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[0] = REF_PIC_LIST_X;
        refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[1] = REF_PIC_LIST_X;
#endif
        Position colPos{ x + xOff, y + yOff };

        clipColPos(colPos.x, colPos.y, pu);

        colPos = Position{ PosType(colPos.x & mask), PosType(colPos.y & mask) };

        const MotionInfo &colMi = pColPic->cs->getMotionInfo(colPos);

        MotionInfo mi;

        found       = false;
        mi.isInter  = true;
        mi.sliceIdx = slice.getIndependentSliceIdx();
        mi.isIBCmot = false;
        if (colMi.isInter && colMi.isIBCmot == false)
        {
          for (unsigned currRefListId = 0; currRefListId < (isBSlice ? 2 : 1); currRefListId++)
          {
            RefPicList currRefPicList = RefPicList(currRefListId);
#if JVET_Y0134_TMVP_REFPIC
            refIdx = 0;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
            refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
            if (getColocatedMVP(pu, currRefPicList, colPos, cColMv, refIdx, true
#if JVET_Y0134_TMVP_REFPIC
                , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                , &refineTmvpFirstPassParams
#endif
            ))
            {
#if JVET_Y0134_TMVP_REFPIC
              mi.refIdx[currRefListId] = refIdx;
#else
              mi.refIdx[currRefListId] = 0;
#endif
              mi.mv[currRefListId]     = cColMv;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              if (refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
              {
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[currRefListId]          = currRefPicList;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubTargetRefIdx[currRefListId]     = TMVP_REFINE_OFF_SET_TARGET_REF_IDX - refIdx;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[currRefListId][0]      = colPos.x;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[currRefListId][1]      = colPos.y;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPicList[currRefListId]    = refineTmvpFirstPassParams.refineTmvpColRefPicList;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPOC[currRefListId]        = refineTmvpFirstPassParams.refineTmvpColRefPOC;
                refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubMi[currRefListId]               = refineTmvpFirstPassParams.refineTmvpMiPtr;
              }
#endif
              found                    = true;
#if GDR_ENABLED
              if (isEncodeGdrClean)
              {
                isSubPuSolid[currRefPicList] = isSubPuSolid[currRefPicList] && cs.isClean(colPos, currRefPicList, refIdx);
              }
#endif
            }
          }
        }
        if (!found)
        {
          mi.mv[0]     = mrgCtx.mvFieldNeighbours[count][0].mv;
          mi.mv[1]     = mrgCtx.mvFieldNeighbours[count][1].mv;
          mi.refIdx[0] = mrgCtx.mvFieldNeighbours[count][0].refIdx;
          mi.refIdx[1] = mrgCtx.mvFieldNeighbours[count][1].refIdx;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          if (mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL0] != REF_PIC_LIST_X)
          {
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[0]          = mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubTargetRefIdx[0]     = mrgCtx.refineTmvpParams.refineTmvpTargetRefIdx[refineTmvpCountL0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[0][0]      = mrgCtx.refineTmvpParams.refineTmvpPosition[refineTmvpCountL0][0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[0][1]      = mrgCtx.refineTmvpParams.refineTmvpPosition[refineTmvpCountL0][1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPicList[0]    = mrgCtx.refineTmvpParams.refineTmvpColRefPicList[refineTmvpCountL0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPOC[0]        = mrgCtx.refineTmvpParams.refineTmvpColRefPOC[refineTmvpCountL0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubMi[0]               = mrgCtx.refineTmvpParams.refineTmvpMiPtr[refineTmvpCountL0];
          }
          if (mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL1] != REF_PIC_LIST_X)
          {
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[1]          = mrgCtx.refineTmvpParams.refineTmvpRefList[refineTmvpCountL1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubTargetRefIdx[1]     = mrgCtx.refineTmvpParams.refineTmvpTargetRefIdx[refineTmvpCountL1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[1][0]      = mrgCtx.refineTmvpParams.refineTmvpPosition[refineTmvpCountL1][0];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[1][1]      = mrgCtx.refineTmvpParams.refineTmvpPosition[refineTmvpCountL1][1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPicList[1]    = mrgCtx.refineTmvpParams.refineTmvpColRefPicList[refineTmvpCountL1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPOC[1]        = mrgCtx.refineTmvpParams.refineTmvpColRefPOC[refineTmvpCountL1];
            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubMi[1]               = mrgCtx.refineTmvpParams.refineTmvpMiPtr[refineTmvpCountL1];
          }
#endif
        }

        mi.interDir = (mi.refIdx[0] != -1 ? 1 : 0) + (mi.refIdx[1] != -1 ? 2 : 0);

        if (isBiPred && mi.interDir == 3)
        {
          mi.interDir  = 1;
          mi.mv[1]     = Mv();
          mi.refIdx[1] = NOT_VALID;
        }
        mi.bcwIdx = BCW_DEFAULT;
        mb.subBuf(g_miScaling.scale(Position{ x, y } - pu.lumaPos()), g_miScaling.scale(Size(puWidth, puHeight)))
          .fill(mi);
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        refineTmvpSbTmvpSubParamsIdx++;
#endif
      }
    }
  }

#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    // the final if it is solid
    mrgCtx.mvSolid[count][0] &= isSubPuSolid[0];
    mrgCtx.mvSolid[count][1] &= isSubPuSolid[1];
  }
#endif

  return true;
}
void PU::spanMotionInfo(PredictionUnit &pu, const MergeCtx &mrgCtx
#if MULTI_HYP_PRED
  , bool skipSpanSCC
#endif
)
{
#if JVET_AL0160_SBSMVP
  if( pu.cu->affine && pu.mergeType == MergeType::SUBPU_ATMVP && pu.colIdx < 0 )
  {
    //printf("pu x/y=%d/%d, w/h=%d/%d, colIdx=%d\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), pu.colIdx);
    spanMotionInfo(pu, mrgCtx.subSpatialPuMvpMiBuf[-1 - pu.colIdx]
#if MULTI_HYP_PRED
      , skipSpanSCC
#endif
    );
  }
  else
#endif
  {
  spanMotionInfo(pu, mrgCtx.subPuMvpMiBuf
#if MULTI_HYP_PRED
    , skipSpanSCC
#endif
  );
  }
}
void PU::spanMotionInfo(PredictionUnit &pu, const MotionBuf& subPuMvpMiBuf
#if MULTI_HYP_PRED
  , bool skipSpanSCC
#endif 
)
{
  MotionBuf mb = pu.getMotionBuf();
  if (!pu.mergeFlag || pu.mergeType == MergeType::DEFAULT_N || pu.mergeType == MergeType::IBC)
  {
    MotionInfo mi;

#if INTRA_TMP
    mi.isInter  = !CU::isIntra(*pu.cu) || pu.cu->tmpFlag;
    mi.isIBCmot = CU::isIBC(*pu.cu) || pu.cu->tmpFlag;
#else
    mi.isInter = !CU::isIntra(*pu.cu);
    mi.isIBCmot = CU::isIBC(*pu.cu);
#endif
    mi.sliceIdx = pu.cu->slice->getIndependentSliceIdx();
#if JVET_AA0070_RRIBC
    mi.rribcFlipType = mi.isIBCmot ? pu.cu->rribcFlipType : 0;
#endif
#if INTER_LIC
    mi.usesLIC = pu.cu->licFlag;
#endif
#if JVET_AC0112_IBC_LIC
#if JVET_AG0136_INTRA_TMP_LIC
    mi.useIbcLic = mi.isIBCmot ? (pu.cu->ibcLicFlag || pu.cu->tmpLicFlag): 0;
#else
    mi.useIbcLic = mi.isIBCmot ? pu.cu->ibcLicFlag : 0;
#endif
#endif
    mi.bcwIdx = pu.cu->bcwIdx;
    if( mi.isInter )
    {
      mi.interDir = pu.interDir;
      mi.useAltHpelIf = pu.cu->imv == IMV_HPEL;

      for( int i = 0; i < NUM_REF_PIC_LIST_01; i++ )
      {
        mi.mv[i]     = pu.mv[i];
        mi.refIdx[i] = pu.refIdx[i];
      }
      if (mi.isIBCmot)
      {
        mi.bv = pu.bv;
      }
    }

    if( pu.cu->affine )
    {
      for( int y = 0; y < mb.height; y++ )
      {
        for( int x = 0; x < mb.width; x++ )
        {
          MotionInfo &dest = mb.at( x, y );
          dest.isInter  = mi.isInter;
          dest.isIBCmot = false;
          dest.interDir = mi.interDir;
          dest.sliceIdx = mi.sliceIdx;
#if INTER_LIC
          dest.usesLIC = mi.usesLIC;
#endif
          dest.bcwIdx = mi.bcwIdx;
          for( int i = 0; i < NUM_REF_PIC_LIST_01; i++ )
          {
            if( mi.refIdx[i] == -1 )
            {
              dest.mv[i] = Mv();
            }
            dest.refIdx[i] = mi.refIdx[i];
          }
        }
      }
    }
#if JVET_AG0098_AMVP_WITH_SBTMVP
    else if (pu.amvpSbTmvpFlag)
    {
      CHECK(subPuMvpMiBuf.area() == 0 || !subPuMvpMiBuf.buf, "Buffer not initialized");
      mb.copyFrom(subPuMvpMiBuf);
    }
#endif
    else
    {
      mb.fill( mi );
    }
  }
  else if (pu.mergeType == MergeType::SUBPU_ATMVP)
  {
    CHECK(subPuMvpMiBuf.area() == 0 || !subPuMvpMiBuf.buf, "Buffer not initialized");
    mb.copyFrom(subPuMvpMiBuf);
  }

  else
  {
    if( isBipredRestriction( pu ) )
    {
      for( int y = 0; y < mb.height; y++ )
      {
        for( int x = 0; x < mb.width; x++ )
        {
          MotionInfo &mi = mb.at( x, y );
          if( mi.interDir == 3 )
          {
            mi.interDir  = 1;
            mi.mv    [1] = Mv();
            mi.refIdx[1] = NOT_VALID;
          }
        }
      }
    }
  }
#if ENABLE_OBMC
#if MULTI_HYP_PRED
  if(!skipSpanSCC)
#endif
  PU::spanSCCInfo(pu);
#endif
}
#if MULTI_PASS_DMVR
void PU::spanDmvrDeltaMvL0(PredictionUnit &pu, Mv* bdmvrSubPuMv0, Mv* bdmvrSubPuMv1, Mv* bdofSubPuMvOffset)
{
#if REFINED_MV_PROPAGATION
  CHECK(pu.bdmvrRefine == false, "this is not possible");
  MotionInfo* puMotionInfoPtr = pu.getMotionBuf().buf;
  int puMotionInfoIncrRow = 1, puMotionInfoIncrColumn = (int)pu.getMotionBuf().stride - (pu.lumaSize().width >> MIN_CU_LOG2); //FIXFIXTORUN
  for (int yStart = 0; yStart < pu.lheight(); yStart += MIN_CU_SIZE)
  {
    for (int xStart = 0; xStart < pu.lwidth(); xStart += MIN_CU_SIZE)
    {
      const int bdofSubPuIdx = (xStart >> BDOF_SUBPU_DIM_LOG2) + (yStart >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE;
      const int bdmvrSubPuIdx = (xStart >> DMVR_SUBCU_WIDTH_LOG2) + (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE;
#if MULTI_PASS_DMVR_EXTENSION
      if ( (pu.cu->bcwIdx != BCW_DEFAULT) || (PU::isSimpleSymmetricGenBiPred(pu) && !PU::isSimpleSymmetricBiPred(pu)) )
      {
        puMotionInfoPtr->mv[0] = bdmvrSubPuMv0[bdmvrSubPuIdx] ;
        puMotionInfoPtr->mv[1] = bdmvrSubPuMv1[bdmvrSubPuIdx] ;
      }
      else
      {
#endif
        puMotionInfoPtr->mv[0] = bdmvrSubPuMv0[bdmvrSubPuIdx] + bdofSubPuMvOffset[bdofSubPuIdx];
        puMotionInfoPtr->mv[1] = bdmvrSubPuMv1[bdmvrSubPuIdx] - bdofSubPuMvOffset[bdofSubPuIdx];
#if MULTI_PASS_DMVR_EXTENSION
      }
#endif
      puMotionInfoPtr += puMotionInfoIncrRow;
    }
    puMotionInfoPtr += puMotionInfoIncrColumn;
  }
#else
  CHECK(pu.bdmvrRefine == false, "this is not possible");
  MotionInfo* puMotionInfoPtr = pu.getMotionBuf().buf;
  ptrdiff_t puMotionInfoIncrRow = 1, puMotionInfoIncrColumn = pu.getMotionBuf().stride - (pu.lumaSize().width >> MIN_CU_LOG2);
  for (int yStart = 0; yStart < pu.lheight(); yStart += MIN_CU_SIZE)
  {
    for (int xStart = 0; xStart < pu.lwidth(); xStart += MIN_CU_SIZE)
    {
      const int bdofSubPuIdx = (xStart >> BDOF_SUBPU_DIM_LOG2) + (yStart >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE;
      const int bdmvrSubPuIdx = (xStart >> DMVR_SUBCU_WIDTH_LOG2) + (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE;
      puMotionInfoPtr->dmvrDeltaMvL0 = bdmvrSubPuMv0[bdmvrSubPuIdx] + bdofSubPuMvOffset[bdofSubPuIdx] - puMotionInfoPtr->mv[0];
      puMotionInfoPtr += puMotionInfoIncrRow;
    }
    puMotionInfoPtr += puMotionInfoIncrColumn;
  }
#endif
}
#endif
#if ENABLE_OBMC
void PU::scalePositionInRef(PredictionUnit& pu,const SPS* sps,  const PPS* pps, RefPicList refList, int refIdx, Position& PosY)
{
  const Picture* refPic = pu.cu->slice->getRefPic( refList, refIdx )->unscaledPic;
  const bool scaled = refPic->isRefScaled(sps, pps );
  if (scaled)
  {
    const SPS* sps = pu.cu->cs->sps;
    ChromaFormat chFmt = sps->getChromaFormatIdc();

    const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio( refList, refIdx );

    int64_t x0Int;
    int64_t y0Int;

    int posX = PosY.x;
    int posY = PosY.y;

    const int posShift = 12;

    int shiftHor = MV_FRACTIONAL_BITS_INTERNAL ;
    int shiftVer = MV_FRACTIONAL_BITS_INTERNAL ;
    int offX = 1 << (posShift - shiftHor - 1);
    int offY = 1 << (posShift - shiftVer - 1);

    x0Int = (posX << (4)) * (int64_t)scalingRatio.x ;
    x0Int = sgn2(x0Int) * ((llabs(x0Int) + ((long long)1 << 7)) >> 8) + ((refPic->getScalingWindow().getWindowLeftOffset() * SPS::getWinUnitX(chFmt)) << (posShift));

    y0Int = (posY << (4)) * (int64_t)scalingRatio.y ;
    y0Int = sgn2(y0Int) * ((llabs(y0Int) + ((long long)1 << 7)) >> 8) + ((refPic->getScalingWindow().getWindowTopOffset() * SPS::getWinUnitY(chFmt)) << (posShift));

    int xInt0 = ((int32_t)x0Int + offX) >> posShift;
    int yInt0 = ((int32_t)y0Int + offY) >> posShift;

    PosY.x = std::min( std::max(xInt0, 0), (int)refPic->unscaledPic->getPicWidthInLumaSamples()  - 1 );
    PosY.y = std::min( std::max(yInt0, 0), (int)refPic->unscaledPic->getPicHeightInLumaSamples() - 1 );
  }
  //else
  //  clipColPos( PosY.x, PosY.y, pu );
}
void PU::spanSCCInfo(PredictionUnit &pu)
{
#if INTRA_OBMC
  if (!pu.cs->sps->getPLTMode() && !pu.cs->sps->getBDPCMEnabledFlag())
#else
  if (!pu.cs->sps->getIBCFlag() && !pu.cs->sps->getPLTMode() && !pu.cs->sps->getBDPCMEnabledFlag())
#endif
  {
    return;
  }

  MotionBuf   mb         = pu.getMotionBuf();
  MotionInfo *motionInfo = mb.buf;

  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask  = ~(scale - 1);
  Mv             cMv, cMv0, cMv1;
  RefPicList     refList;
  int            refIdx;
  Position       posY, posY0, posY1;
  const Picture *pRefPic0;
  const Picture *pRefPic1;

  for (int y = 0; y < mb.height; y++)
  {
    for (int x = 0; x < mb.width; x++)
    {
      motionInfo[x].isRefSCC    = false;
      motionInfo[x].isRefRefSCC = false;
#if INTRA_OBMC
      motionInfo[x].isSCC = CU::isPLT(*pu.cu) || (pu.cu->bdpcmMode != BdpcmMode::NONE);
#else
      motionInfo[x].isSCC       = CU::isIBC(*pu.cu) || CU::isPLT(*pu.cu);
#endif
#if INTRA_OBMC
      if ((CU::isInter(*pu.cu) || CU::isIBC(*pu.cu)) && motionInfo[x].isInter && (motionInfo[x].interDir == 1 || motionInfo[x].interDir == 2))
#else
      if (CU::isInter(*pu.cu) && motionInfo[x].isInter && !motionInfo[x].isIBCmot && (motionInfo[x].interDir == 1 || motionInfo[x].interDir == 2))
#endif
      {
        cMv     = motionInfo[x].mv[motionInfo[x].interDir - 1];
        refList = motionInfo[x].interDir == 1 ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
        refIdx  = motionInfo[x].refIdx[motionInfo[x].interDir - 1];
        CHECK(refIdx < 0, "unidirectional inter prediction should have a valid refIdx");
        cMv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        posY.x = pu.Y().x + (x << MIN_CU_LOG2) + cMv.getHor();
        posY.y = pu.Y().y + (y << MIN_CU_LOG2) + cMv.getVer();
        clipColPos(posY.x, posY.y, pu);
#if INTRA_OBMC
        if (!CU::isIBC(*pu.cu))
        {
#endif
          scalePositionInRef(pu, pu.cs->slice->getSPS(), pu.cs->slice->getPPS(), refList, refIdx, posY);
#if INTRA_OBMC
        }
#endif
        posY.x = (posY.x & mask);
        posY.y = (posY.y & mask);
#if INTRA_OBMC
        const PredictionUnit* puRef = nullptr;
        if (CU::isIBC(*pu.cu))
        {
          puRef = pu.cs->getPURestricted(posY, pu, pu.chType);
          if (!puRef)
          {
            continue;
          }
        }
        const MotionInfo &miRef = (CU::isIBC(*pu.cu) ? puRef->cs->getMotionInfo(posY) : pu.cu->slice->getRefPic(refList, refIdx)->unscaledPic->cs->getMotionInfo(posY));
#else
        const MotionInfo &miRef = pu.cu->slice->getRefPic(refList, refIdx)->cs->getMotionInfo(posY);
#endif
        motionInfo[x].isRefSCC    = miRef.isSCC;
        motionInfo[x].isRefRefSCC = miRef.isRefSCC;
      }
#if INTRA_OBMC
      else if ((CU::isInter(*pu.cu) || CU::isIBC(*pu.cu)) && motionInfo[x].isInter && motionInfo[x].interDir == 3)
#else
      else if (CU::isInter(*pu.cu) && motionInfo[x].isInter && !motionInfo[x].isIBCmot && motionInfo[x].interDir == 3)
#endif
      {
#if INTRA_OBMC
        pRefPic0 = CU::isIBC(*pu.cu) ? pu.cs->picture : pu.cu->slice->getRefPic(REF_PIC_LIST_0, motionInfo[x].refIdx[0])->unscaledPic;
#else
        pRefPic0 = pu.cu->slice->getRefPic(REF_PIC_LIST_0, motionInfo[x].refIdx[0])->unscaledPic;
#endif
        cMv0 = motionInfo[x].mv[0];
        cMv0.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        posY0.x = pu.Y().x + (x << MIN_CU_LOG2) + cMv0.getHor();
        posY0.y = pu.Y().y + (y << MIN_CU_LOG2) + cMv0.getVer();
        clipColPos(posY0.x, posY0.y, pu);
#if INTRA_OBMC
        if (!CU::isIBC(*pu.cu))
        {
#endif
          scalePositionInRef(pu, pu.cs->slice->getSPS(), pu.cs->slice->getPPS(), REF_PIC_LIST_0, motionInfo[x].refIdx[0], posY0);
#if INTRA_OBMC
        }
#endif
        posY0.x = (posY0.x & mask);
        posY0.y = (posY0.y & mask);
#if INTRA_OBMC
        const PredictionUnit* puRef0 = nullptr;
        const MotionInfo* mi0Ref = CU::isIBC(*pu.cu) ? nullptr : &pRefPic0->cs->getMotionInfo(posY0);
        if (CU::isIBC(*pu.cu))
        {
          puRef0 = pu.cs->getPURestricted(posY0, pu, pu.chType);
          if (puRef0)
          {
            mi0Ref = &puRef0->cs->getMotionInfo(posY0);
          }
        }
#else
        const MotionInfo &mi0Ref     = pRefPic0->cs->getMotionInfo(posY0);
#endif
#if INTRA_OBMC
        pRefPic1 = CU::isIBC(*pu.cu) ? pu.cs->picture : pu.cu->slice->getRefPic(REF_PIC_LIST_1, motionInfo[x].refIdx[1])->unscaledPic;
#else
        pRefPic1 = pu.cu->slice->getRefPic(REF_PIC_LIST_1, motionInfo[x].refIdx[1])->unscaledPic;
#endif
        cMv1 = motionInfo[x].mv[1];
        cMv1.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
        posY1.x = pu.Y().x + (x << MIN_CU_LOG2) + cMv1.getHor();
        posY1.y = pu.Y().y + (y << MIN_CU_LOG2) + cMv1.getVer();
        clipColPos(posY1.x, posY1.y, pu);
#if INTRA_OBMC
        if (!CU::isIBC(*pu.cu))
        {
#endif
          scalePositionInRef(pu, pu.cs->slice->getSPS(), pu.cs->slice->getPPS(), REF_PIC_LIST_1, motionInfo[x].refIdx[1], posY1);
#if INTRA_OBMC
        }
#endif
        posY1.x = (posY1.x & mask);
        posY1.y = (posY1.y & mask);
#if INTRA_OBMC
        const PredictionUnit* puRef1 = nullptr;
        const MotionInfo* mi1Ref = CU::isIBC(*pu.cu) ? nullptr : &pRefPic1->cs->getMotionInfo(posY1);
        if (CU::isIBC(*pu.cu))
        {
          puRef1 = pu.cs->getPURestricted(posY1, pu, pu.chType);
          if (puRef1)
          {
            mi1Ref = &puRef1->cs->getMotionInfo(posY1);
          }
        }

        motionInfo[x].isRefSCC = (mi0Ref ? mi0Ref->isSCC : 0) || (mi1Ref ? mi1Ref->isSCC : 0);
        motionInfo[x].isRefRefSCC = (mi0Ref ? mi0Ref->isRefSCC : 0) || (mi1Ref ? mi1Ref->isRefSCC : 0);
#else
        const MotionInfo& mi1Ref = pRefPic1->cs->getMotionInfo(posY1);
        motionInfo[x].isRefSCC    = mi0Ref.isSCC || mi1Ref.isSCC;
        motionInfo[x].isRefRefSCC = mi0Ref.isRefSCC || mi1Ref.isRefSCC;
#endif
      }
    }
    motionInfo += mb.stride;
  }
}
#endif
void PU::applyImv( PredictionUnit& pu, MergeCtx &mrgCtx, InterPrediction *interPred )
{
  if( !pu.mergeFlag )
  {
    if( pu.interDir != 2 /* PRED_L1 */ )
    {
      pu.mvd[0].changeTransPrecAmvr2Internal(pu.cu->imv);
      unsigned mvpIdx = pu.mvpIdx[0];
      AMVPInfo amvpInfo;
#if !JVET_AE0169_BIPREDICTIVE_IBC && !JVET_AC0104_IBC_BVD_PREDICTION
      if (CU::isIBC(*pu.cu))
      {
        PU::fillIBCMvpCand(pu, amvpInfo
        );
      }
      else
#endif
      PU::fillMvpCand(pu, REF_PIC_LIST_0, pu.refIdx[0], amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                    , interPred
#endif
      );
      pu.mvpNum[0] = amvpInfo.numCand;
      pu.mvpIdx[0] = mvpIdx;
      pu.mv[0]     = amvpInfo.mvCand[mvpIdx] + pu.mvd[0];
      pu.mv[0].foldToStorageBitDepth();
#if !JVET_AE0169_BIPREDICTIVE_IBC && !JVET_AC0104_IBC_BVD_PREDICTION
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
      if (CU::isIBC(*pu.cu))
      {
        pu.mv[0].regulateMv(pu.getBvType());
      }
#else
#if JVET_AA0070_RRIBC
      if (CU::isIBC(*pu.cu) && pu.cu->rribcFlipType == 1)
      {
        pu.mv[0].setVer(0);
      }
      else if (CU::isIBC(*pu.cu) && pu.cu->rribcFlipType == 2)
      {
        pu.mv[0].setHor(0);
      }
#endif
#endif
#endif
    }

    if (pu.interDir != 1 /* PRED_L0 */)
    {
      if( !( pu.cu->cs->picHeader->getMvdL1ZeroFlag() && pu.interDir == 3 ) && pu.cu->imv )/* PRED_BI */
      {
        pu.mvd[1].changeTransPrecAmvr2Internal(pu.cu->imv);
      }
      unsigned mvpIdx = pu.mvpIdx[1];
      AMVPInfo amvpInfo;
      PU::fillMvpCand(pu, REF_PIC_LIST_1, pu.refIdx[1], amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                    , interPred
#endif
      );
      pu.mvpNum[1] = amvpInfo.numCand;
      pu.mvpIdx[1] = mvpIdx;
      pu.mv[1]     = amvpInfo.mvCand[mvpIdx] + pu.mvd[1];
      pu.mv[1].foldToStorageBitDepth();
#if !JVET_AE0169_BIPREDICTIVE_IBC && !JVET_AC0104_IBC_BVD_PREDICTION
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
      if (CU::isIBC(*pu.cu))
      {
        pu.mv[1].regulateMv(pu.getBvType());
      }
#else
#if JVET_AA0070_RRIBC
      if (CU::isIBC(*pu.cu) && pu.cu->rribcFlipType == 1)
      {
        pu.mv[1].setVer(0);
      }
      else if (CU::isIBC(*pu.cu) && pu.cu->rribcFlipType == 2)
      {
        pu.mv[1].setHor(0);
      }
#endif
#endif
#endif
    }
  }
  else
  {
    // this function is never called for merge
    THROW("unexpected");
    PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        nullptr,
#endif
        pu, mrgCtx, 0);

    mrgCtx.setMergeInfo( pu, pu.mergeIdx );
  }
  PU::spanMotionInfo( pu, mrgCtx );
}

bool PU::isBiRefScaled(const CodingStructure& cs, const int refIdx0, const int refIdx1)
{
  const bool isResamplingPossible = cs.sps->getRprEnabledFlag();
  if (!isResamplingPossible)
  {
    return false;
  }

  const bool ref0IsScaled = refIdx0 < 0 || refIdx0 >= MAX_NUM_REF
    ? false
    : isResamplingPossible && cs.slice->getRefPic(REF_PIC_LIST_0, refIdx0)->isRefScaled(cs.sps, cs.pps);
  const bool ref1IsScaled = refIdx1 < 0 || refIdx1 >= MAX_NUM_REF
    ? false
    : isResamplingPossible && cs.slice->getRefPic(REF_PIC_LIST_1, refIdx1)->isRefScaled(cs.sps, cs.pps);

  return (ref0IsScaled || ref1IsScaled);
}

bool PU::isSimpleSymmetricBiPred(const PredictionUnit &pu)
{
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (CU::isIBC(*pu.cu))
  {
    return false;
  }
#endif
  const int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
  const int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

  if (refIdx0 >= 0 && refIdx1 >= 0)
  {
    const Slice *slice = pu.cu->slice;

    if (slice->getRefPic(REF_PIC_LIST_0, refIdx0)->longTerm || slice->getRefPic(REF_PIC_LIST_1, refIdx1)->longTerm)
    {
      return false;
    }

#if !MULTI_PASS_DMVR_EXTENSION
    if (pu.cu->bcwIdx != BCW_DEFAULT)
    {
      return false;
    }
#endif
    if (WPScalingParam::isWeighted(slice->getWpScaling(REF_PIC_LIST_0, refIdx0))
        || WPScalingParam::isWeighted(slice->getWpScaling(REF_PIC_LIST_1, refIdx1)))
    {
      return false;
    }

    const int poc0 = slice->getRefPOC(REF_PIC_LIST_0, refIdx0);
    const int poc1 = slice->getRefPOC(REF_PIC_LIST_1, refIdx1);
    const int poc  = slice->getPOC();

    return poc - poc0 == poc1 - poc;
  }

  return false;
}
#if MULTI_PASS_DMVR_EXTENSION
bool PU::isSimpleSymmetricGenBiPred(const PredictionUnit &pu)
{
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (CU::isIBC(*pu.cu))
  {
    return false;
  }
#endif
  const int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
  const int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

  if (refIdx0 >= 0 && refIdx1 >= 0)
  {
    const Slice *slice = pu.cu->slice;

    if (slice->getRefPic(REF_PIC_LIST_0, refIdx0)->longTerm || slice->getRefPic(REF_PIC_LIST_1, refIdx1)->longTerm)
    {
      return false;
    }
#if !MULTI_PASS_DMVR_EXTENSION
    if (pu.cu->bcwIdx != BCW_DEFAULT)
    {
      return false;
    }
#endif

    if (WPScalingParam::isWeighted(slice->getWpScaling(REF_PIC_LIST_0, refIdx0))
        || WPScalingParam::isWeighted(slice->getWpScaling(REF_PIC_LIST_1, refIdx1)))
    {
      return false;
    }

    const int poc0 = slice->getRefPOC(REF_PIC_LIST_0, refIdx0);
    const int poc1 = slice->getRefPOC(REF_PIC_LIST_1, refIdx1);
    const int poc  = slice->getPOC();

    //return poc - poc0 == poc1 - poc;
    if ((poc - poc0)*(poc - poc1) < 0)
    {
      {
        return true;
      }
    }
  }

  return false;
}
#endif

#if JVET_AJ0097_BDOF_LDB
#if JVET_AL0081_BDOF_LDB_MV_REFINE
uint8_t PU::getLdbMvRefineMode(const PredictionUnit& pu)
{
  if (pu.lwidth() * pu.lheight() <= 32)
  {
    return 0;
  }
  return 1;
}
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
bool PU::isMergeIndexBDOFCondition(const PredictionUnit& pu)
{
  if (pu.cu->cs->sps->getUseAltCost() == false)
  {
    return true;
  }

  if (pu.mergeFlag)
  {
    if (pu.mergeIdx % 2 == 0)
    {
      return false;
    }
  }
  return true;
}
#endif
bool PU::isBiPredFromSameDirUnEqDistPoc(const PredictionUnit& pu, bool resetRefIdx, int refIdx0, int refIdx1)
{
  if (!(pu.cs->sps->getBDOFEnabledFlag() && !pu.cs->picHeader->getBdofDisabledFlag()))
  {
    return false;
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (CU::isIBC(*pu.cu))
  {
    return false;
  }
#endif
#if INTER_LIC
  if (pu.cu->licFlag)
  {
    return false;
  }
#endif
  if (resetRefIdx)
  {
    CHECK(refIdx0 != -99 && refIdx1 != -99, "this is not possible");
    refIdx0 = pu.refIdx[0];
    refIdx1 = pu.refIdx[1];
  }
  if (refIdx0 >= 0 && refIdx1 >= 0)
  {
    if (pu.cu->slice->getRefPic(REF_PIC_LIST_0, refIdx0)->longTerm
      || pu.cu->slice->getRefPic(REF_PIC_LIST_1, refIdx1)->longTerm)
    {
      return false;
    }
    const int poc0 = pu.cu->slice->getRefPOC(REF_PIC_LIST_0, refIdx0);
    const int poc1 = pu.cu->slice->getRefPOC(REF_PIC_LIST_1, refIdx1);
    const int poc = pu.cu->slice->getPOC();
    if ((poc - poc0) * (poc - poc1) < 0)
    {
      return false;
    }
    else
    {
      if (poc0 == poc1)
      {
        return false;
      }
      else
      {
        return true;
      }
    }
  }
  return false;
}
#endif

void PU::restrictBiPredMergeCandsOne(PredictionUnit &pu)
{
  if (PU::isBipredRestriction(pu))
  {
    if (pu.interDir == 3)
    {
      pu.interDir = 1;
      pu.refIdx[1] = -1;
      pu.mv[1] = Mv(0, 0);
      pu.cu->bcwIdx = BCW_DEFAULT;
#if MULTI_HYP_PRED
      pu.addHypData.clear();
      pu.numAddHyps = 0;
      pu.numSignalledHyps = 0;
#endif
    }
  }
}

void PU::getGeoMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    const PredictionUnit &pu, MergeCtx& geoMrgCtx)
{
  MergeCtx tmpMergeCtx;

  const uint32_t maxNumMergeCand = pu.cs->sps->getMaxNumMergeCand();
  geoMrgCtx.numValidMergeCand = 0;

#if GPM_BASE_CHANGE
  const uint32_t maxNumGeoMergeCand = pu.cs->sps->getMaxNumGeoCand();
#if GPM_EXTENSION
  uint32_t mvdTh = pu.cs->sps->getUseGeoMmvd() ? PU::getBDMVRMvdThreshold(pu) : 1;
#else
  uint32_t mvdTh = 1;
#endif
#endif

#if GDR_ENABLED
  CodingStructure &cs = *pu.cs;
  const bool       isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
#endif
  for (int32_t i = 0; i < GEO_MAX_NUM_UNI_CANDS; i++)
  {
    geoMrgCtx.bcwIdx[i]                           = BCW_DEFAULT;
    geoMrgCtx.interDirNeighbours[i]               = 0;
    geoMrgCtx.mvFieldNeighbours[i][0].refIdx      = NOT_VALID;
    geoMrgCtx.mvFieldNeighbours[i][1].refIdx      = NOT_VALID;
    geoMrgCtx.mvFieldNeighbours[i][0].mv          = Mv();
    geoMrgCtx.mvFieldNeighbours[i][1].mv          = Mv();
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      geoMrgCtx.mvSolid[i][0] = true;
      geoMrgCtx.mvSolid[i][1] = true;
    }
#endif
    geoMrgCtx.useAltHpelIf[i] = false;
#if MULTI_HYP_PRED
    geoMrgCtx.addHypNeighbours[i].clear();
#endif
#if INTER_LIC
    geoMrgCtx.licFlags[i] = false;
#if JVET_AG0276_NLIC
    geoMrgCtx.altLMFlag[i] = false;
    geoMrgCtx.altLMParaNeighbours[i].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    geoMrgCtx.setDefaultLICParamToCtx(i);
#endif
#endif
  }

  PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      refineTmvpInterPred,
#endif
      pu, tmpMergeCtx, 0
#if GPM_EXTENSION
    , -1, (pu.gpmDirMode == 0) ? false : true
#endif
  );

#if GPM_EXTENSION
  if (pu.gpmDirMode)
  {
    //CHECK(!is4GPM, "is4GPM should be on when gpmDirMode is not 0");

    geoMrgCtx = tmpMergeCtx;
    geoMrgCtx.numValidMergeCand = maxNumMergeCand;
    for (int32_t i = 0; i < maxNumMergeCand; i++)
    {
      geoMrgCtx.useAltHpelIf[i] = false;
      geoMrgCtx.bcwIdx[i] = BCW_DEFAULT;
#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if JVET_AG0276_NLIC
      bool isLic = geoMrgCtx.licFlags[i];
#endif
#endif
      geoMrgCtx.licFlags[i] = false;
#if JVET_AG0276_NLIC
      geoMrgCtx.altLMFlag[i] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      geoMrgCtx.licInheritPara[i] = false;
      if (pu.cu->geoFlag)
      {
        geoMrgCtx.setInheritAndLICFlags(i);
#if JVET_AG0276_NLIC
        if (isLic && !geoMrgCtx.licInheritPara[i])
        {
          geoMrgCtx.setLICParamUsingAltLM(i);
          geoMrgCtx.setInheritAndLICFlags(i);
        }
#endif
      }
#else
      geoMrgCtx.setDefaultLICParamToCtx(i);
#endif
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if (!pu.cu->geoFlag)
      {
#endif
        geoMrgCtx.altLMParaNeighbours[i].resetAltLinearModel();
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      }
#endif
#endif
#endif
#if MULTI_HYP_PRED
      geoMrgCtx.addHypNeighbours[i].clear();
#endif
    }
    return;
  }
#endif

  for (int32_t i = 0; i < maxNumMergeCand; i++)
  {
    int parity = i & 1;
    if( tmpMergeCtx.interDirNeighbours[i] & (0x01 + parity) )
    {
      geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 1 + parity;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].mv = Mv(0, 0);
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][parity].mv = tmpMergeCtx.mvFieldNeighbours[i][parity].mv;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].refIdx = -1;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][parity].refIdx =
        tmpMergeCtx.mvFieldNeighbours[i][parity].refIdx;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if JVET_AG0276_NLIC
      bool isLic = tmpMergeCtx.licFlags[i];
#endif
      geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
      geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand] = false;
      if (pu.cu->geoFlag)
      {
        for (int comp = 0; comp < 3; comp++)
        {
          geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][parity][comp] = tmpMergeCtx.licScale[i][parity][comp];
          geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][!parity][comp] = 32;
          geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][parity][comp] = tmpMergeCtx.licOffset[i][parity][comp];
          geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][!parity][comp] = 0;
        }
#if JVET_AG0276_NLIC
        geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
        geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
        if (isLic && !geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand])
        {
          geoMrgCtx.setLICParamUsingAltLM(geoMrgCtx.numValidMergeCand);
          geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
        }
#endif
      }
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Mv         mv         = tmpMergeCtx.mvFieldNeighbours[i][parity].mv;
        int        refIdx     = tmpMergeCtx.mvFieldNeighbours[i][parity].refIdx;
        RefPicList refPicList = parity ? REF_PIC_LIST_1 : REF_PIC_LIST_0;

        geoMrgCtx.mvSolid[geoMrgCtx.numValidMergeCand][!parity] = true;
        geoMrgCtx.mvSolid[geoMrgCtx.numValidMergeCand][parity]  = tmpMergeCtx.mvSolid[i][parity];
        geoMrgCtx.mvValid[geoMrgCtx.numValidMergeCand][!parity] = true;
        geoMrgCtx.mvValid[geoMrgCtx.numValidMergeCand][parity] =
          cs.isClean(pu.Y().bottomRight(), mv, refPicList, refIdx);
      }
#endif
#if GPM_BASE_CHANGE
      if (geoMrgCtx.xCheckSimilarMotion(geoMrgCtx.numValidMergeCand, mvdTh))
      {
        continue;
      }
#endif
      geoMrgCtx.numValidMergeCand++;
      if (geoMrgCtx.numValidMergeCand == GEO_MAX_NUM_UNI_CANDS)
      {
        return;
      }
      continue;
    }

    if (tmpMergeCtx.interDirNeighbours[i] & (0x02 - parity))
    {
      geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 2 - parity;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].mv =
        tmpMergeCtx.mvFieldNeighbours[i][!parity].mv;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][parity].mv = Mv(0, 0);
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].refIdx =
        tmpMergeCtx.mvFieldNeighbours[i][!parity].refIdx;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][parity].refIdx = -1;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if JVET_AG0276_NLIC
      bool isLic = tmpMergeCtx.licFlags[i];
#endif
      geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
      geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand] = false;
      if (pu.cu->geoFlag)
      {
        for (int comp = 0; comp < 3; comp++)
        {
          geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licScale[i][!parity][comp];
          geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][parity][comp] = 32;
          geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licOffset[i][!parity][comp];
          geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][parity][comp] = 0;
        }
#if JVET_AG0276_NLIC
        geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
        geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
        if (isLic && !geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand])
        {
          geoMrgCtx.setLICParamUsingAltLM(geoMrgCtx.numValidMergeCand);
          geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
        }
#endif
      }
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Mv         mv         = tmpMergeCtx.mvFieldNeighbours[i][!parity].mv;
        int        refIdx     = tmpMergeCtx.mvFieldNeighbours[i][!parity].refIdx;
        RefPicList refPicList = !parity ? REF_PIC_LIST_1 : REF_PIC_LIST_0;

        geoMrgCtx.mvSolid[geoMrgCtx.numValidMergeCand][!parity] = tmpMergeCtx.mvSolid[i][!parity];
        geoMrgCtx.mvSolid[geoMrgCtx.numValidMergeCand][parity]  = true;
        geoMrgCtx.mvValid[geoMrgCtx.numValidMergeCand][!parity] =
          cs.isClean(pu.Y().bottomRight(), mv, refPicList, refIdx);
        geoMrgCtx.mvValid[geoMrgCtx.numValidMergeCand][parity] = true;
      }
#endif
#if GPM_BASE_CHANGE
      if (geoMrgCtx.xCheckSimilarMotion(geoMrgCtx.numValidMergeCand, mvdTh))
      {
        continue;
      }
#endif
      geoMrgCtx.numValidMergeCand++;
      if (geoMrgCtx.numValidMergeCand == GEO_MAX_NUM_UNI_CANDS)
      {
        return;
      }
    }
  }
#if GPM_BASE_CHANGE
  // add more parity based geo candidates, in an opposite parity rule
  if (geoMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    for (int32_t i = 0; i < maxNumMergeCand; i++)
    {
      int parity = i & 1;
      if (tmpMergeCtx.interDirNeighbours[i] == 3)
      {
        geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 2 - parity;

        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].mv = tmpMergeCtx.mvFieldNeighbours[i][!parity].mv;
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][ parity].mv = Mv(0, 0);

        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].refIdx = tmpMergeCtx.mvFieldNeighbours[i][!parity].refIdx;
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][ parity].refIdx = -1;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if JVET_AG0276_NLIC
        bool isLic = tmpMergeCtx.licFlags[i];
#endif
        geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
        geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand] = false;
        if (pu.cu->geoFlag)
        {
          for (int comp = 0; comp < 3; comp++)
          {
            geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licScale[i][!parity][comp];
            geoMrgCtx.licScale[geoMrgCtx.numValidMergeCand][parity][comp] = 32;
            geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licOffset[i][!parity][comp];
            geoMrgCtx.licOffset[geoMrgCtx.numValidMergeCand][parity][comp] = 0;
          }
#if JVET_AG0276_NLIC
          geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
          geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
          if (isLic && !geoMrgCtx.licInheritPara[geoMrgCtx.numValidMergeCand])
          {
            geoMrgCtx.setLICParamUsingAltLM(geoMrgCtx.numValidMergeCand);
            geoMrgCtx.setInheritAndLICFlags(geoMrgCtx.numValidMergeCand);
          }
#endif
        }
#endif
        if (geoMrgCtx.xCheckSimilarMotion(geoMrgCtx.numValidMergeCand, mvdTh))
        {
          continue;
        }
        geoMrgCtx.numValidMergeCand++;
        if (geoMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
        {
          return;
        }
      }
    }
  }

  // add at most two average based geo candidates
  if (geoMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    // add one L0 cand by averaging the first two available L0 candidates
    int cnt = 0;
    int firstAvailRefIdx = -1;
    Mv  avgMv;
    avgMv.setZero();
    for (int i = 0; i < geoMrgCtx.numValidMergeCand; i++)
    {
      if (cnt == 2)
      {
        break;
      }
      if (geoMrgCtx.interDirNeighbours[i] == 1)
      {
        avgMv += geoMrgCtx.mvFieldNeighbours[i][0].mv;
        if (firstAvailRefIdx == -1)
        {
          firstAvailRefIdx = geoMrgCtx.mvFieldNeighbours[i][0].refIdx;
        }
        cnt++;
      }
    }
    if (cnt == 2)
    {
      avgMv >>= 1;

      geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 1;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][0].setMvField(avgMv, firstAvailRefIdx);
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][1].setMvField(Mv(0, 0), NOT_VALID);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
      geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
      geoMrgCtx.setDefaultLICParamToCtx(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
      geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
      if (!geoMrgCtx.xCheckSimilarMotion(geoMrgCtx.numValidMergeCand, mvdTh))
      {
        geoMrgCtx.numValidMergeCand++;
      }
      if (geoMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }

    // add one L1 cand by averaging the first two available L1 candidates
    cnt = 0;
    firstAvailRefIdx = -1;
    avgMv.setZero();
    for (int i = 0; i < geoMrgCtx.numValidMergeCand; i++)
    {
      if (cnt == 2)
      {
        break;
      }
      if (geoMrgCtx.interDirNeighbours[i] == 2)
      {
        avgMv += geoMrgCtx.mvFieldNeighbours[i][1].mv;
        if (firstAvailRefIdx == -1)
        {
          firstAvailRefIdx = geoMrgCtx.mvFieldNeighbours[i][1].refIdx;
        }
        cnt++;
      }
    }
    if (cnt == 2)
    {
      avgMv >>= 1;
      geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 2;
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][1].setMvField(avgMv, firstAvailRefIdx);
      geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][0].setMvField(Mv(0, 0), NOT_VALID);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
      geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
      geoMrgCtx.setDefaultLICParamToCtx(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
      geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
      if (!geoMrgCtx.xCheckSimilarMotion(geoMrgCtx.numValidMergeCand, mvdTh))
      {
        geoMrgCtx.numValidMergeCand++;
      }
      if (geoMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }
  }

  if (geoMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    const Slice& slice = *pu.cs->slice;
    int         iNumRefIdx = std::min(slice.getNumRefIdx(REF_PIC_LIST_0), slice.getNumRefIdx(REF_PIC_LIST_1));

    int r = 0;
    int refcnt = 0;

    for (int32_t i = geoMrgCtx.numValidMergeCand; i < maxNumGeoMergeCand; i++)
    {
      int parity = i & 1;
      if (0x01 + parity)
      {
        geoMrgCtx.interDirNeighbours[geoMrgCtx.numValidMergeCand] = 1 + parity;
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].mv = Mv(0, 0);
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][ parity].mv = Mv(0, 0);
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][!parity].refIdx = -1;
        geoMrgCtx.mvFieldNeighbours[geoMrgCtx.numValidMergeCand][ parity].refIdx = r;

        if (refcnt == iNumRefIdx - 1)
        {
          r = 0;
        }
        else
        {
          ++r;
          ++refcnt;
        }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
        geoMrgCtx.licFlags[geoMrgCtx.numValidMergeCand] = false;
        geoMrgCtx.setDefaultLICParamToCtx(geoMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
        geoMrgCtx.altLMParaNeighbours[geoMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
        geoMrgCtx.numValidMergeCand++;

        if (geoMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
        {
          return;
        }
      }
    }
  }
#endif
}

#if ENABLE_OBMC
void PU::spanGeoMotionInfoOnePart( PredictionUnit& pu
#if GPM_EXTENSION
                                 , bool hasRefine
                                 , Mv*  bdofSubPuMvOffset
#endif
)
{
  MotionInfo mi;
  mi.isInter = true; //!CU::isIntra(*pu.cu);
  mi.isIBCmot = false; //  CU::isIBC(*pu.cu);
  mi.sliceIdx = pu.cu->slice->getIndependentSliceIdx();
#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  mi.usesLIC = pu.cu->licFlag;
#else
  mi.usesLIC = false;
#endif
#endif
  mi.bcwIdx = BCW_DEFAULT;

  if (mi.isInter)
  {
    mi.interDir = pu.interDir;
    mi.useAltHpelIf = false;
    for (int i = 0; i < NUM_REF_PIC_LIST_01; i++)
    {
      mi.mv[i] = pu.mv[i];
      mi.refIdx[i] = pu.refIdx[i];
    }
    if (mi.isIBCmot)
    {
      mi.bv = pu.bv;
    }
  }

#if GPM_EXTENSION && MULTI_PASS_DMVR
  if (hasRefine)
  {
    const int dx = std::min<int>(pu.lwidth(), BDOF_SUBPU_DIM);
    const int dy = std::min<int>(pu.lheight(), BDOF_SUBPU_DIM);
    int subPuIdx = 0;
    const int bioSubPuIdxStrideIncr = BDOF_SUBPU_STRIDE - std::max(1, (int)(pu.lwidth() >> BDOF_SUBPU_DIM_LOG2));

    for (int yStart = 0; yStart < pu.lheight(); yStart += dy)
    {
      for (int xStart = 0; xStart < pu.lwidth(); xStart += dx)
      {
        mi.mv[0] = pu.mv[0] + bdofSubPuMvOffset[subPuIdx];
        mi.mv[1] = pu.mv[1] - bdofSubPuMvOffset[subPuIdx];

        subPuIdx++;
        MotionBuf subMb = pu.cs->getMotionBuf(Area(pu.lx() + xStart, pu.ly() + yStart, dx, dy));
        subMb.fill(mi);
      }
      subPuIdx += bioSubPuIdxStrideIncr;
    }
    return;
  }
#endif

  MotionBuf mb = pu.getMotionBuf();

  if (pu.cu->affine)
  {
    mi.mv[0].setZero(); // to make sure filling of MV in unused reference list
    mi.mv[1].setZero();

    mb.fill(mi);
    if (pu.refIdx[0] >= 0)
    {
      PU::setAllAffineMv(pu, pu.mvAffi[0][0], pu.mvAffi[0][1], pu.mvAffi[0][2], REF_PIC_LIST_0);
    }
    if (pu.refIdx[1] >= 0)
    {
      PU::setAllAffineMv(pu, pu.mvAffi[1][0], pu.mvAffi[1][1], pu.mvAffi[1][2], REF_PIC_LIST_1);
    }
  }
  else
  {
    mb.fill(mi);
  }
}
#endif

void PU::spanGeoMotionInfo( PredictionUnit &pu,
                            const MergeCtx &geoMrgCtx,
#if GPM_EXTENSION
                            const AffineMergeCtx& geoAffMrgCtx,
#endif
                            const uint8_t splitDir,
                            const MergeIdxPair &candIdx
#if GPM_EXTENSION
                          , Mv* bdofSubPuMvOffsetPart0
                          , Mv* bdofSubPuMvOffsetPart1
#endif
)
{
  pu.geoSplitDir  = splitDir;
  pu.geoMergeIdx  = candIdx;
  MotionBuf mb = pu.getMotionBuf();

  MotionInfo biMv;
  biMv.isInter  = true;
  biMv.sliceIdx = pu.cs->slice->getIndependentSliceIdx();

  const uint8_t &candIdx0 = candIdx[0];
  const uint8_t &candIdx1 = candIdx[1];

#if GPM_EXTENSION
  const int numGpmInterCand = pu.cu->cs->sps->getNumGpmInterCand();
  bool isIntra0 = candIdx0 >= numGpmInterCand;
  bool isIntra1 = candIdx1 >= numGpmInterCand;
#endif

#if GPM_EXTENSION
  Mv affMvBuf0[2][(MAX_CU_SIZE >> 2) * (MAX_CU_SIZE >> 2)];
  Mv affMvBuf1[2][(MAX_CU_SIZE >> 2) * (MAX_CU_SIZE >> 2)];
  int affMvBufStride = MAX_CU_SIZE >> 2;

  const uint8_t orgDir = pu.interDir;

  if (pu.gpmAffFlag[0])
  {
    pu.gpmPartAffType[0] = geoAffMrgCtx.affineType[candIdx0];
    CHECK(pu.gpmPartAffType[0] == AffineModel::NUM, "Invalid affine type");
    pu.gpmPartRefIdx[0][0] = pu.gpmPartRefIdx[0][1] = -1;

    pu.interDir = geoAffMrgCtx.interDirNeighbours[candIdx0];
    pu.cu->affineType = geoAffMrgCtx.affineType[candIdx0];
    const MvField* mvFieldCpmv0 = geoAffMrgCtx.mvFieldNeighbours[candIdx0][0];
    const MvField* mvFieldCpmv1 = geoAffMrgCtx.mvFieldNeighbours[candIdx0][1];
    const MvField* mvFieldCpmv2 = geoAffMrgCtx.mvFieldNeighbours[candIdx0][2];

    if (mvFieldCpmv0[REF_PIC_LIST_0].refIdx >= 0)
    {
      PU::setAllAffineMv(pu, mvFieldCpmv0[REF_PIC_LIST_0].mv, mvFieldCpmv1[REF_PIC_LIST_0].mv, mvFieldCpmv2[REF_PIC_LIST_0].mv, REF_PIC_LIST_0);

      pu.gpmPartRefIdx[0][REF_PIC_LIST_0]    = mvFieldCpmv0[REF_PIC_LIST_0].refIdx;

      pu.gpmPartmvAffi[0][REF_PIC_LIST_0][0] = mvFieldCpmv0[REF_PIC_LIST_0].mv;
      pu.gpmPartmvAffi[0][REF_PIC_LIST_0][1] = mvFieldCpmv1[REF_PIC_LIST_0].mv;
      pu.gpmPartmvAffi[0][REF_PIC_LIST_0][2] = mvFieldCpmv2[REF_PIC_LIST_0].mv;

    }

    if (mvFieldCpmv0[REF_PIC_LIST_1].refIdx >= 0)
    {
      PU::setAllAffineMv(pu, mvFieldCpmv0[REF_PIC_LIST_1].mv, mvFieldCpmv1[REF_PIC_LIST_1].mv, mvFieldCpmv2[REF_PIC_LIST_1].mv, REF_PIC_LIST_1);

      pu.gpmPartRefIdx[0][REF_PIC_LIST_1]    = mvFieldCpmv0[REF_PIC_LIST_1].refIdx;
      pu.gpmPartmvAffi[0][REF_PIC_LIST_1][0] = mvFieldCpmv0[REF_PIC_LIST_1].mv;
      pu.gpmPartmvAffi[0][REF_PIC_LIST_1][1] = mvFieldCpmv1[REF_PIC_LIST_1].mv;
      pu.gpmPartmvAffi[0][REF_PIC_LIST_1][2] = mvFieldCpmv2[REF_PIC_LIST_1].mv;
    }

    MotionInfo* pMiBuf = mb.buf;
    Mv* pMvBuf0 = affMvBuf0[0];
    Mv* pMvBuf1 = affMvBuf0[1];
    for (int y = 0; y < mb.height; y++)
    {
      for (int x = 0; x < mb.width; x++)
      {
        pMvBuf0[x] = mvFieldCpmv0[REF_PIC_LIST_0].refIdx >= 0 ? pMiBuf[x].mv[0] : Mv();
        pMvBuf1[x] = mvFieldCpmv0[REF_PIC_LIST_1].refIdx >= 0 ? pMiBuf[x].mv[1] : Mv();
      }
      pMiBuf += mb.stride;
      pMvBuf0 += affMvBufStride;
      pMvBuf1 += affMvBufStride;
    }
  }

  if (pu.gpmAffFlag[1])
  {
    pu.gpmPartAffType[1] = geoAffMrgCtx.affineType[candIdx1];
    CHECK(pu.gpmPartAffType[1] == AffineModel::NUM, "Invalid affine type");
    pu.gpmPartRefIdx[1][0] = pu.gpmPartRefIdx[1][1] = -1;

    pu.interDir = geoAffMrgCtx.interDirNeighbours[candIdx1];
    pu.cu->affineType = geoAffMrgCtx.affineType[candIdx1];
    const MvField* mvFieldCpmv0 = geoAffMrgCtx.mvFieldNeighbours[candIdx1][0];
    const MvField* mvFieldCpmv1 = geoAffMrgCtx.mvFieldNeighbours[candIdx1][1];
    const MvField* mvFieldCpmv2 = geoAffMrgCtx.mvFieldNeighbours[candIdx1][2];

    if (mvFieldCpmv0[REF_PIC_LIST_0].refIdx >= 0)
    {
      PU::setAllAffineMv(pu, mvFieldCpmv0[REF_PIC_LIST_0].mv, mvFieldCpmv1[REF_PIC_LIST_0].mv, mvFieldCpmv2[REF_PIC_LIST_0].mv, REF_PIC_LIST_0);

      pu.gpmPartRefIdx[1][REF_PIC_LIST_0]    = mvFieldCpmv0[REF_PIC_LIST_0].refIdx;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_0][0] = mvFieldCpmv0[REF_PIC_LIST_0].mv;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_0][1] = mvFieldCpmv1[REF_PIC_LIST_0].mv;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_0][2] = mvFieldCpmv2[REF_PIC_LIST_0].mv;
    }

    if (mvFieldCpmv0[REF_PIC_LIST_1].refIdx >= 0)
    {
      PU::setAllAffineMv(pu, mvFieldCpmv0[REF_PIC_LIST_1].mv, mvFieldCpmv1[REF_PIC_LIST_1].mv, mvFieldCpmv2[REF_PIC_LIST_1].mv, REF_PIC_LIST_1);

      pu.gpmPartRefIdx[1][REF_PIC_LIST_1]    = mvFieldCpmv0[REF_PIC_LIST_1].refIdx;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_1][0] = mvFieldCpmv0[REF_PIC_LIST_1].mv;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_1][1] = mvFieldCpmv1[REF_PIC_LIST_1].mv;
      pu.gpmPartmvAffi[1][REF_PIC_LIST_1][2] = mvFieldCpmv2[REF_PIC_LIST_1].mv;
    }

    MotionInfo* pMiBuf = mb.buf;
    Mv* pMvBuf0 = affMvBuf1[0];
    Mv* pMvBuf1 = affMvBuf1[1];
    for (int y = 0; y < mb.height; y++)
    {
      for (int x = 0; x < mb.width; x++)
      {
        pMvBuf0[x] = mvFieldCpmv0[REF_PIC_LIST_0].refIdx >= 0 ? pMiBuf[x].mv[0] : Mv();
        pMvBuf1[x] = mvFieldCpmv0[REF_PIC_LIST_1].refIdx >= 0 ? pMiBuf[x].mv[1] : Mv();
      }
      pMiBuf += mb.stride;
      pMvBuf0 += affMvBufStride;
      pMvBuf1 += affMvBufStride;
    }
  }

  pu.interDir = orgDir;
#endif

#if GPM_EXTENSION
  int interDirIdx0 = isIntra0 ? -1 : (pu.gpmAffFlag[0] ? geoAffMrgCtx.interDirNeighbours[candIdx0] : geoMrgCtx.interDirNeighbours[candIdx0]);
  int interDirIdx1 = isIntra1 ? -1 : (pu.gpmAffFlag[1] ? geoAffMrgCtx.interDirNeighbours[candIdx1] : geoMrgCtx.interDirNeighbours[candIdx1]);
  const bool extMMVD = pu.cs->picHeader->getGPMMMVDTableFlag();
  Mv mvOffset0[2] = { Mv(), Mv() };
  Mv mvOffset1[2] = { Mv(), Mv() };
  Mv deltaMv;

  bool mmvdFlag0 = pu.geoMMVDFlag[0];
  int mmvdIdx0 = mmvdFlag0 ? pu.geoMMVDIdx[0] : -1;

  bool mmvdFlag1 = pu.geoMMVDFlag[1];
  int mmvdIdx1 = mmvdFlag1 ? pu.geoMMVDIdx[1] : -1;

  if (mmvdFlag0)
  {
    if (geoMrgCtx.interDirNeighbours[candIdx0] == 3)
    {
      if (!pu.cs->slice->getCheckLDC())
      {
        interDirIdx0 = (candIdx0 % 2) + 1;
      }
    }

    deltaMv = getGpmMmvdOffset(extMMVD, mmvdIdx0);

    if (interDirIdx0 == 1)
    {
      mvOffset0[0] = deltaMv;
    }
    else if (interDirIdx0 == 2)
    {
      mvOffset0[1] = deltaMv;
    }
    else
    {
      const int refListIdx0 = geoMrgCtx.mvFieldNeighbours[candIdx0][0].refIdx;
      const int refListIdx1 = geoMrgCtx.mvFieldNeighbours[candIdx0][1].refIdx;
      getGpmMmvdOffsetBi(pu, refListIdx0, refListIdx1, deltaMv, mvOffset0);
    }
  }

  if (mmvdFlag1)
  {
    if (geoMrgCtx.interDirNeighbours[candIdx1] == 3)
    {
      if (!pu.cs->slice->getCheckLDC())
      {
        interDirIdx1 = (candIdx1 % 2) + 1;
      }
    }

    deltaMv = getGpmMmvdOffset(extMMVD, mmvdIdx1);

    if (interDirIdx1 == 1)
    {
      mvOffset1[0] = deltaMv;
    }
    else if (interDirIdx1 == 2)
    {
      mvOffset1[1] = deltaMv;
    }
    else
    {
      const int refListIdx0 = geoMrgCtx.mvFieldNeighbours[candIdx1][0].refIdx;
      const int refListIdx1 = geoMrgCtx.mvFieldNeighbours[candIdx1][1].refIdx;
      getGpmMmvdOffsetBi(pu, refListIdx0, refListIdx1, deltaMv, mvOffset1);
    }
  }

#endif

#if !GPM_BASE_CHANGE
  if( geoMrgCtx.interDirNeighbours[candIdx0] == 1 && geoMrgCtx.interDirNeighbours[candIdx1] == 2 )
  {
    biMv.interDir  = 3;
    biMv.mv[0]     = geoMrgCtx.mvFieldNeighbours[candIdx0][0].mv;
    biMv.mv[1]     = geoMrgCtx.mvFieldNeighbours[candIdx1][1].mv;
    biMv.refIdx[0] = geoMrgCtx.mvFieldNeighbours[candIdx0][0].refIdx;
    biMv.refIdx[1] = geoMrgCtx.mvFieldNeighbours[candIdx1][1].refIdx;
  }
  else if( geoMrgCtx.interDirNeighbours[candIdx0] == 2 && geoMrgCtx.interDirNeighbours[candIdx1] == 1 )
  {
    biMv.interDir  = 3;
    biMv.mv[0]     = geoMrgCtx.mvFieldNeighbours[candIdx1][0].mv;
    biMv.mv[1]     = geoMrgCtx.mvFieldNeighbours[candIdx0][1].mv;
    biMv.refIdx[0] = geoMrgCtx.mvFieldNeighbours[candIdx1][0].refIdx;
    biMv.refIdx[1] = geoMrgCtx.mvFieldNeighbours[candIdx0][1].refIdx;
  }
  else if( geoMrgCtx.interDirNeighbours[candIdx0] == 1 && geoMrgCtx.interDirNeighbours[candIdx1] == 1 )
  {
    biMv.interDir = 1;
    biMv.mv[0]     = geoMrgCtx.mvFieldNeighbours[candIdx1][0].mv;
    biMv.mv[1] = Mv(0, 0);
    biMv.refIdx[0] = geoMrgCtx.mvFieldNeighbours[candIdx1][0].refIdx;
    biMv.refIdx[1] = -1;
  }
  else if( geoMrgCtx.interDirNeighbours[candIdx0] == 2 && geoMrgCtx.interDirNeighbours[candIdx1] == 2 )
  {
    biMv.interDir = 2;
    biMv.mv[0] = Mv(0, 0);
    biMv.mv[1]     = geoMrgCtx.mvFieldNeighbours[candIdx1][1].mv;
    biMv.refIdx[0] = -1;
    biMv.refIdx[1] = geoMrgCtx.mvFieldNeighbours[candIdx1][1].refIdx;
  }
#endif

#if JVET_AJ0107_GPM_SHAPE_ADAPT
  const int whIdx       = pu.cs->sps->getUseGeoShapeAdapt() ? Clip3(0, GEO_NUM_CU_SHAPES - 1, floorLog2(pu.lwidth()) - floorLog2(pu.lheight()) + GEO_SQUARE_IDX) : GEO_SQUARE_IDX;
  const int angle       = g_geoParams[g_gpmSplitDir[whIdx][splitDir]].angleIdx;
  const int distanceIdx = g_geoParams[g_gpmSplitDir[whIdx][splitDir]].distanceIdx;
#else
  const int angle       = g_geoParams[splitDir].angleIdx;
  const int distanceIdx = g_geoParams[splitDir].distanceIdx;
#endif

  int tpmMask = 0;
  int lookUpY = 0, motionIdx = 0;
  bool isFlip    = angle >= 13 && angle <= 27;
  int distanceX = angle;
  int distanceY = (distanceX + (GEO_NUM_ANGLES >> 2)) % GEO_NUM_ANGLES;
  int offsetX = (-(int)pu.lwidth()) >> 1;
  int offsetY = (-(int)pu.lheight()) >> 1;
  if (distanceIdx > 0)
  {
    if (angle % 16 == 8 || (angle % 16 != 0 && pu.lheight() >= pu.lwidth()))
    {
      offsetY += angle < 16 ? ((distanceIdx * pu.lheight()) >> 3) : -(int)((distanceIdx * pu.lheight()) >> 3);
    }
    else
    {
      offsetX += angle < 16 ? ((distanceIdx * pu.lwidth()) >> 3) : -(int)((distanceIdx * pu.lwidth()) >> 3);
    }
  }

#if GPM_EXTENSION
  Mv* pMvBufP0L0 = affMvBuf0[0];
  Mv* pMvBufP0L1 = affMvBuf0[1];
  Mv* pMvBufP1L0 = affMvBuf1[0];
  Mv* pMvBufP1L1 = affMvBuf1[1];
#endif

  for (int y = 0; y < mb.height; y++)
  {
    lookUpY = (2 * (4 * y + offsetY) + 5) * g_dis[distanceY];
    for (int x = 0; x < mb.width; x++)
    {
#if GPM_EXTENSION
#if MULTI_PASS_DMVR && REFINED_MV_PROPAGATION
      Position samplePos(x << MIN_CU_LOG2, y << MIN_CU_LOG2);
      int bdofSubIdx = (samplePos.y >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE + (samplePos.x >> BDOF_SUBPU_DIM_LOG2);
      Mv refinedOffset0 = pu.gpmDmvrRefine[0] ? bdofSubPuMvOffsetPart0[bdofSubIdx] : Mv();
      Mv refinedOffset1 = pu.gpmDmvrRefine[1] ? bdofSubPuMvOffsetPart1[bdofSubIdx] : Mv();
#else
      Mv refinedOffset0 = Mv();
      Mv refinedOffset1 = Mv();
#endif
#endif

#if INTER_LIC
      mb.at(x, y).usesLIC = false;
#endif
#if GPM_BASE_CHANGE || BASE_STRUCTURE
      mb.at(x, y).isIBCmot = false;
      mb.at(x, y).useAltHpelIf = false;
      mb.at(x, y).bcwIdx = BCW_DEFAULT;
#endif
      motionIdx = (2 * (4 * x + offsetX) + 5) * g_dis[distanceX] + lookUpY;
#if GPM_BASE_CHANGE
      tpmMask = motionIdx <= 0 ? (1 - isFlip) : isFlip;
#if GPM_EXTENSION
      if (tpmMask == 0 && isIntra0)
      {
        mb.at(x, y).isInter = false;
        mb.at(x, y).interDir = MAX_UCHAR;
        mb.at(x, y).refIdx[0] = -1;
        mb.at(x, y).refIdx[1] = -1;
        mb.at(x, y).mv[0] = Mv();
        mb.at(x, y).mv[1] = Mv();
        mb.at(x, y).sliceIdx = biMv.sliceIdx;
      }
      else if (tpmMask == 0)
#else
      if (tpmMask == 0)
#endif
#else
      tpmMask = abs(motionIdx) < 32 ? 2 : (motionIdx <= 0 ? (1 - isFlip) : isFlip);
      if (tpmMask == 2)
      {
        mb.at(x, y).isInter = true;
        mb.at(x, y).interDir = biMv.interDir;
        mb.at(x, y).refIdx[0] = biMv.refIdx[0];
        mb.at(x, y).refIdx[1] = biMv.refIdx[1];
        mb.at(x, y).mv[0] = biMv.mv[0];
        mb.at(x, y).mv[1] = biMv.mv[1];
        mb.at(x, y).sliceIdx = biMv.sliceIdx;
      }
      else if (tpmMask == 0)
#endif
      {
        mb.at(x, y).isInter = true;
#if GPM_EXTENSION
        mb.at(x, y).gpmPartIdx = 0;
        if (pu.gpmAffFlag[0])
        {
          mb.at(x, y).interDir  = geoAffMrgCtx.interDirNeighbours[candIdx0];
          mb.at(x, y).refIdx[0] = geoAffMrgCtx.mvFieldNeighbours[candIdx0][0][0].refIdx;
          mb.at(x, y).refIdx[1] = geoAffMrgCtx.mvFieldNeighbours[candIdx0][0][1].refIdx;
          mb.at(x, y).mv[0]     = pMvBufP0L0[x];
          mb.at(x, y).mv[1]     = pMvBufP0L1[x];
        }
        else
        {
#endif
#if GPM_EXTENSION
            mb.at(x, y).interDir = interDirIdx0;
            mb.at(x, y).refIdx[0] = (interDirIdx0 == 1 || interDirIdx0 == 3) ? geoMrgCtx.mvFieldNeighbours[candIdx0][0].refIdx : -1;
            mb.at(x, y).refIdx[1] = (interDirIdx0 == 2 || interDirIdx0 == 3) ? geoMrgCtx.mvFieldNeighbours[candIdx0][1].refIdx : -1;
            mb.at(x, y).mv[0] = pu.gpmDmvrRefine[0] ? geoMrgCtx.mvFieldNeighbours[candIdx0][0].mv + refinedOffset0 : geoMrgCtx.mvFieldNeighbours[candIdx0][0].mv + mvOffset0[0];
            mb.at(x, y).mv[1] = pu.gpmDmvrRefine[0] ? geoMrgCtx.mvFieldNeighbours[candIdx0][1].mv - refinedOffset0 : geoMrgCtx.mvFieldNeighbours[candIdx0][1].mv + mvOffset0[1];
            if (interDirIdx0 == 1)
            {
              mb.at(x, y).mv[1] = Mv();
            }
            else if (interDirIdx0 == 2)
            {
              mb.at(x, y).mv[0] = Mv();
            }
#else
            mb.at(x, y).interDir = geoMrgCtx.interDirNeighbours[candIdx0];
            mb.at(x, y).refIdx[0] = geoMrgCtx.mvFieldNeighbours[candIdx0][0].refIdx;
            mb.at(x, y).refIdx[1] = geoMrgCtx.mvFieldNeighbours[candIdx0][1].refIdx;
            mb.at(x, y).mv[0] = geoMrgCtx.mvFieldNeighbours[candIdx0][0].mv;
            mb.at(x, y).mv[1] = geoMrgCtx.mvFieldNeighbours[candIdx0][1].mv;
#endif
#if GPM_EXTENSION
        }
#endif
        mb.at(x, y).sliceIdx = biMv.sliceIdx;
      }
#if GPM_EXTENSION
      else if (tpmMask == 1 && isIntra1)
      {
        mb.at(x, y).isInter = false;
        mb.at(x, y).interDir = MAX_UCHAR;
        mb.at(x, y).refIdx[0] = -1;
        mb.at(x, y).refIdx[1] = -1;
        mb.at(x, y).mv[0] = Mv();
        mb.at(x, y).mv[1] = Mv();
        mb.at(x, y).sliceIdx = biMv.sliceIdx;
      }
#endif
      else
      {
        mb.at(x, y).isInter = true;
#if GPM_EXTENSION
        mb.at(x, y).gpmPartIdx = 1;
        if (pu.gpmAffFlag[1])
        {
          mb.at(x, y).interDir  = geoAffMrgCtx.interDirNeighbours[candIdx1];
          mb.at(x, y).refIdx[0] = geoAffMrgCtx.mvFieldNeighbours[candIdx1][0][0].refIdx;
          mb.at(x, y).refIdx[1] = geoAffMrgCtx.mvFieldNeighbours[candIdx1][0][1].refIdx;
          mb.at(x, y).mv[0]     = pMvBufP1L0[x];
          mb.at(x, y).mv[1]     = pMvBufP1L1[x];
        }
        else
        {
          mb.at(x, y).interDir = interDirIdx1;
          mb.at(x, y).refIdx[0] = (interDirIdx1 == 1 || interDirIdx1 == 3) ? geoMrgCtx.mvFieldNeighbours[candIdx1][0].refIdx : -1;
          mb.at(x, y).refIdx[1] = (interDirIdx1 == 2 || interDirIdx1 == 3) ? geoMrgCtx.mvFieldNeighbours[candIdx1][1].refIdx : -1;

          mb.at(x, y).mv[0] = pu.gpmDmvrRefine[1] ? geoMrgCtx.mvFieldNeighbours[candIdx1][0].mv + refinedOffset1 : geoMrgCtx.mvFieldNeighbours[candIdx1][0].mv + mvOffset1[0];
          mb.at(x, y).mv[1] = pu.gpmDmvrRefine[1] ? geoMrgCtx.mvFieldNeighbours[candIdx1][1].mv - refinedOffset1 : geoMrgCtx.mvFieldNeighbours[candIdx1][1].mv + mvOffset1[1];
          if (interDirIdx1 == 1)
          {
            mb.at(x, y).mv[1] = Mv();
          }
          else if (interDirIdx1 == 2)
          {
            mb.at(x, y).mv[0] = Mv();
          }
        }
#else
        mb.at(x, y).interDir = geoMrgCtx.interDirNeighbours[candIdx1];
        mb.at(x, y).refIdx[0] = geoMrgCtx.mvFieldNeighbours[candIdx1][0].refIdx;
        mb.at(x, y).refIdx[1] = geoMrgCtx.mvFieldNeighbours[candIdx1][1].refIdx;
        mb.at(x, y).mv[0]     = geoMrgCtx.mvFieldNeighbours[candIdx1][0].mv;
        mb.at(x, y).mv[1]     = geoMrgCtx.mvFieldNeighbours[candIdx1][1].mv;
#endif
        mb.at(x, y).sliceIdx = biMv.sliceIdx;
      }
    }
#if GPM_EXTENSION
    pMvBufP0L0 += affMvBufStride;
    pMvBufP0L1 += affMvBufStride;
    pMvBufP1L0 += affMvBufStride;
    pMvBufP1L1 += affMvBufStride;
#endif
  }
#if ENABLE_OBMC
  PU::spanSCCInfo(pu);
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  spanLicFlags(pu, pu.cu->licFlag);
#endif
}

void PU::getNeighborAffineInfo(const PredictionUnit& pu, int& numNeighborAvai, int& numNeighborAffine)
{
  const Position& posLT = pu.Y().topLeft();
  const Position& posRT = pu.Y().topRight();
  const Position& posLB = pu.Y().bottomLeft();
  const int neighborNum = 5;
  const PredictionUnit* neighbor[neighborNum];
  neighbor[0] = pu.cs->getPURestricted(posRT.offset(0, -1), pu, pu.chType); // above
  neighbor[1] = pu.cs->getPURestricted(posLB.offset(-1, 0), pu, pu.chType); // left
  neighbor[2] = pu.cs->getPURestricted(posRT.offset(1, -1), pu, pu.chType); // above-right
  neighbor[3] = pu.cs->getPURestricted(posLB.offset(-1, 1), pu, pu.chType); // left-bottom
  neighbor[4] = pu.cs->getPURestricted(posLT.offset(-1, -1), pu, pu.chType); // above-left
  numNeighborAvai = 0;
  numNeighborAffine = 0;
  for (int i = 0; i < neighborNum; i++)
  {
    if (neighbor[i] != nullptr)
    {
      numNeighborAvai++;
      numNeighborAffine += neighbor[i]->cu->affine;
    }
  }
}


#if GPM_EXTENSION
bool PU::gpmIntraAvail(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseGeo())
  {
    return false;
  }

  if (!pu.cs->sps->getUseGeoIntra())
  {
    return false;
  }

  return true;
}
#endif

#if GPM_EXTENSION || JVET_AC0112_IBC_GPM
void PU::getGeoIntraMPMs(const PredictionUnit& pu, uint8_t* mpm, uint8_t splitDir, uint8_t shape
#if DIMD
  , int dimdMode
#endif
#if TIMD
  , int timdMode
#endif
)
{
  bool includedMode[NUM_INTRA_MODE] = { 0 };
  int numValidMPM = 0;

  mpm[numValidMPM++] = g_geoAngle2IntraAng[g_geoParams[splitDir].angleIdx];
  includedMode[mpm[0]] = true;

#if DIMD
  if (dimdMode != -1)
  {
    mpm[numValidMPM] = dimdMode;
    if (!includedMode[mpm[numValidMPM]])
    {
      includedMode[mpm[numValidMPM++]] = true;
    }
  }
#endif

#if TIMD
  if (timdMode != -1)
  {
    mpm[numValidMPM] = MAP131TO67(timdMode);
    if (!includedMode[mpm[numValidMPM]])
    {
      includedMode[mpm[numValidMPM++]] = true;
      if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
      {
        return;
      }
    }
  }
#endif

  const CompArea& area = pu.block(COMPONENT_Y);

  const Position posA  = area.topRight().offset(0, -1);
  const Position posAR = area.topRight().offset(1, -1);
  const Position posL  = area.bottomLeft().offset(-1, 0);
  const Position posBL = area.bottomLeft().offset(-1, 1);
  const Position posAL = area.topLeft().offset(-1, -1);

  if (shape == GEO_TM_SHAPE_L || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puLeft = pu.cs->getPURestricted(posL, pu, ChannelType::LUMA);
    if (puLeft && CU::isIntra(*puLeft->cu))
    {
      mpm[numValidMPM] = PU::getIntraDirLuma(*puLeft);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_A || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puAbove = pu.cs->getPURestricted(posA, pu, ChannelType::LUMA);
    if (puAbove && CU::isIntra(*puAbove->cu))
    {
      mpm[numValidMPM] = PU::getIntraDirLuma(*puAbove);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_L || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puBelowLeft = pu.cs->getPURestricted(posBL, pu, ChannelType::LUMA);
    if (puBelowLeft && CU::isIntra(*puBelowLeft->cu))
    {
      mpm[numValidMPM] = PU::getIntraDirLuma(*puBelowLeft);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
        {
          return;
        }
      }
    }
  }

  if (shape == GEO_TM_SHAPE_A || shape == GEO_TM_SHAPE_AL)
  {
    const PredictionUnit* puAboveRight = pu.cs->getPURestricted(posAR, pu, ChannelType::LUMA);
    if (puAboveRight && CU::isIntra(*puAboveRight->cu))
    {
      mpm[numValidMPM] = PU::getIntraDirLuma(*puAboveRight);
      if (!includedMode[mpm[numValidMPM]])
      {
        includedMode[mpm[numValidMPM++]] = true;
        if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
        {
          return;
        }
      }
    }
  }

  const PredictionUnit* puAboveLeft = pu.cs->getPURestricted(posAL, pu, ChannelType::LUMA);
  if (puAboveLeft && CU::isIntra(*puAboveLeft->cu))
  {
    mpm[numValidMPM] = PU::getIntraDirLuma(*puAboveLeft);
    if (!includedMode[mpm[numValidMPM]])
    {
      includedMode[mpm[numValidMPM++]] = true;
      if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
      {
        return;
      }
    }
  }

  if (numValidMPM > 0)
  {
    mpm[numValidMPM] = (mpm[0] > DIA_IDX) ? (mpm[0] - 32) : (mpm[0] + 32);
    if (!includedMode[mpm[numValidMPM]])
    {
      includedMode[mpm[numValidMPM++]] = true;
      if (numValidMPM == GEO_MAX_NUM_INTRA_CANDS)
      {
        return;
      }
    }
  }

  while (numValidMPM < GEO_MAX_NUM_INTRA_CANDS)
  {
    mpm[numValidMPM] = PLANAR_IDX;
    numValidMPM++;
  }

  return;
}
#endif

#if GPM_EXTENSION
bool PU::isAffineGPMValid(const PredictionUnit& pu)
{
  if ( !pu.cu->slice->getSPS()->getUseAffine() || !pu.cu->slice->getSPS()->getUseGeo() )
  {
    return false;
  }
  if (pu.cu->slice->getSPS()->getMaxNumGpmAffCand() == 0)
  {
    return false;
  }

  return true;
}

void PU::getGeoAffMergeCandidates(PredictionUnit& pu, AffineMergeCtx& gpmAffMrgCtx, InterPrediction* pcInterPred
#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  , AffineMergeCtx* affMergeCtx
#endif
)
{
  AffineMergeCtx tmpMergeCtx;

  const uint32_t maxNumGeoMergeCand = std::min(AFFINE_MRG_MAX_NUM_CANDS, (int)pu.cs->sps->getMaxNumGpmAffCand());

  gpmAffMrgCtx.numValidMergeCand = 0;
  gpmAffMrgCtx.maxNumMergeCand = maxNumGeoMergeCand;

  for (int i = 0; i < maxNumGeoMergeCand; i++)
  {
    for (int mvNum = 0; mvNum < AFFINE_MAX_NUM_CP; mvNum++)
    {
      gpmAffMrgCtx.mvFieldNeighbours[i][mvNum][0].setMvField(Mv(), -1);
      gpmAffMrgCtx.mvFieldNeighbours[i][mvNum][1].setMvField(Mv(), -1);
    }
    gpmAffMrgCtx.interDirNeighbours[i] = 0;
    gpmAffMrgCtx.affineType[i] = AffineModel::_6_PARAMS;

    gpmAffMrgCtx.mergeType[i] = MergeType::DEFAULT_N;
    gpmAffMrgCtx.bcwIdx[i] = BCW_DEFAULT;
#if INTER_LIC
    gpmAffMrgCtx.licFlags[i] = false;
#if JVET_AG0276_NLIC
    gpmAffMrgCtx.altLMFlag[i] = false;
    gpmAffMrgCtx.altLMParaNeighbours[i].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    gpmAffMrgCtx.setDefaultLICParamToCtx(i);
#endif
#endif
#if JVET_AL0160_SBSMVP
    gpmAffMrgCtx.colIdx[i] = 0;
#endif
  }

#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (affMergeCtx == NULL)
#endif
  {
    PU::getAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        pcInterPred, nullptr, nullptr,
#endif
        pu, tmpMergeCtx, -1,
#if AFFINE_MMVD
      false,
#endif
      true);
  }
#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  else
  {
    tmpMergeCtx.numValidMergeCand = affMergeCtx->numValidMergeCand;
    memcpy(tmpMergeCtx.interDirNeighbours,  affMergeCtx->interDirNeighbours, tmpMergeCtx.numValidMergeCand * sizeof( tmpMergeCtx.interDirNeighbours[0] ) );
    memcpy(tmpMergeCtx.affineType,          affMergeCtx->affineType,         tmpMergeCtx.numValidMergeCand * sizeof( tmpMergeCtx.affineType[0] )         );
    memcpy(tmpMergeCtx.bcwIdx,              affMergeCtx->bcwIdx,             tmpMergeCtx.numValidMergeCand * sizeof( tmpMergeCtx.bcwIdx[0] )             );
    memcpy(tmpMergeCtx.mvFieldNeighbours,   affMergeCtx->mvFieldNeighbours,  tmpMergeCtx.numValidMergeCand * sizeof( tmpMergeCtx.mvFieldNeighbours[0] )  );
#if INTER_LIC
    memcpy(tmpMergeCtx.licFlags, affMergeCtx->licFlags, tmpMergeCtx.numValidMergeCand * sizeof(bool));
#endif  
}
#endif

#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
  bool useInherited = pu.cu->geoFlag;
#endif
  int affCandIdx = 0;
  for (int32_t i = 0; i < tmpMergeCtx.numValidMergeCand; i++)
  {
    if (tmpMergeCtx.mergeType[i] == MergeType::SUBPU_ATMVP)
    {
      continue;
    }
    int parity = affCandIdx & 1;
    affCandIdx++;

    if (tmpMergeCtx.interDirNeighbours[i] & (0x01 + parity))
    {
      const int curIdx = gpmAffMrgCtx.numValidMergeCand;

      gpmAffMrgCtx.interDirNeighbours[curIdx] = 1 + parity;
      gpmAffMrgCtx.affineType[curIdx] = tmpMergeCtx.affineType[i];

      for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
      {
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].mv     = Mv(0, 0);
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].refIdx = -1;

        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][ parity].mv     = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][parity].mv;
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][ parity].refIdx = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][parity].refIdx;
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
#if JVET_AG0276_NLIC
      bool isLic = tmpMergeCtx.licFlags[i];
#endif
      gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
      gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand] = false;
      if (useInherited)
      {
        for (int comp = 0; comp < 3; comp++)
        {
          gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][parity][comp] = tmpMergeCtx.licScale[i][parity][comp];
          gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = 32;
          gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][parity][comp] = tmpMergeCtx.licOffset[i][parity][comp];
          gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = 0;
        }
#if JVET_AG0276_NLIC
        gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
        gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
        if (isLic && !gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand])
        {
          gpmAffMrgCtx.setLICParamUsingAltLM(gpmAffMrgCtx.numValidMergeCand);
          gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
        }
#endif
      }
#endif
      if (gpmAffMrgCtx.xCheckSimilarMotion(curIdx))
      {
        continue;
      }

      gpmAffMrgCtx.numValidMergeCand++;

      if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
      continue;
    }

    if (tmpMergeCtx.interDirNeighbours[i] & (0x02 - parity))
    {
      const int curIdx = gpmAffMrgCtx.numValidMergeCand;

      gpmAffMrgCtx.interDirNeighbours[curIdx] = 2 - parity;
      gpmAffMrgCtx.affineType[curIdx] = tmpMergeCtx.affineType[i];

      for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
      {
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].mv     = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][!parity].mv;
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].refIdx = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][!parity].refIdx;

        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][ parity].mv     = Mv(0, 0);
        gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][ parity].refIdx = -1;
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
#if JVET_AG0276_NLIC
      bool isLic = tmpMergeCtx.licFlags[i];
#endif
      gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
      gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand] = false;
      if (useInherited)
      {
        for (int comp = 0; comp < 3; comp++)
        {
          gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licScale[i][!parity][comp];
          gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][parity][comp] = 32;
          gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licOffset[i][!parity][comp];
          gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][parity][comp] = 0;
        }
#if JVET_AG0276_NLIC
        gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
        gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
        if (isLic && !gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand])
        {
          gpmAffMrgCtx.setLICParamUsingAltLM(gpmAffMrgCtx.numValidMergeCand);
          gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
        }
#endif
      }
#endif
      if (gpmAffMrgCtx.xCheckSimilarMotion(curIdx))
      {
        continue;
      }

      gpmAffMrgCtx.numValidMergeCand++;
      if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }
  }

  // add more parity based geo candidates, in an opposite parity rule
  if (gpmAffMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    affCandIdx = 0;
    for (int32_t i = 0; i < tmpMergeCtx.numValidMergeCand; i++)
    {
      if (tmpMergeCtx.mergeType[i] == MergeType::SUBPU_ATMVP)
      {
        continue;
      }
      int parity = affCandIdx & 1;
      affCandIdx++;

      if (tmpMergeCtx.interDirNeighbours[i] == 3)
      {
        const int curIdx = gpmAffMrgCtx.numValidMergeCand;


        gpmAffMrgCtx.interDirNeighbours[curIdx] = 2 - parity;

        gpmAffMrgCtx.affineType[curIdx] = tmpMergeCtx.affineType[i];

        for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
        {
          gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].mv     = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][!parity].mv;
          gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][!parity].refIdx = tmpMergeCtx.mvFieldNeighbours[i][cpmvIdx][!parity].refIdx;

          gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][parity].mv     = Mv(0, 0);
          gpmAffMrgCtx.mvFieldNeighbours[curIdx][cpmvIdx][parity].refIdx = -1;
        }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
#if JVET_AG0276_NLIC
        bool isLic = tmpMergeCtx.licFlags[i];
#endif
        gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
        gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand] = false;
        if (useInherited)
        {
          for (int comp = 0; comp < 3; comp++)
          {
            gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licScale[i][!parity][comp];
            gpmAffMrgCtx.licScale[gpmAffMrgCtx.numValidMergeCand][parity][comp] = 32;
            gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][!parity][comp] = tmpMergeCtx.licOffset[i][!parity][comp];
            gpmAffMrgCtx.licOffset[gpmAffMrgCtx.numValidMergeCand][parity][comp] = 0;
          }
#if JVET_AG0276_NLIC
          gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand] = tmpMergeCtx.altLMParaNeighbours[i];
#endif
          gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
          if (isLic && !gpmAffMrgCtx.licInheritPara[gpmAffMrgCtx.numValidMergeCand])
          {
            gpmAffMrgCtx.setLICParamUsingAltLM(gpmAffMrgCtx.numValidMergeCand);
            gpmAffMrgCtx.setInheritAndLICFlags(gpmAffMrgCtx.numValidMergeCand);
          }
#endif
        }
#endif
        if (gpmAffMrgCtx.xCheckSimilarMotion(curIdx))
        {
          continue;
        }
        gpmAffMrgCtx.numValidMergeCand++;

        if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
        {
          return;
        }
      }
    }
  }

  // add at most two average based geo candidates
  if (gpmAffMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    // add one L0 cand by averaging the first two available L0 candidates
    int cnt = 0;
    int firstAvailRefIdx = -1;
    Mv  avgMv[3];
    avgMv[0].setZero();
    avgMv[1].setZero();
    avgMv[2].setZero();

    for (int i = 0; i < gpmAffMrgCtx.numValidMergeCand; i++)
    {
      if (cnt == 2)
      {
        break;
      }
      if (gpmAffMrgCtx.interDirNeighbours[i] == 1)
      {
        avgMv[0] += gpmAffMrgCtx.mvFieldNeighbours[i][0][0].mv;
        avgMv[1] += gpmAffMrgCtx.mvFieldNeighbours[i][1][0].mv;
        avgMv[2] += gpmAffMrgCtx.mvFieldNeighbours[i][2][0].mv;

        if (firstAvailRefIdx == -1)
        {
          firstAvailRefIdx = gpmAffMrgCtx.mvFieldNeighbours[i][0][0].refIdx;
        }
        cnt++;
      }
    }
    if (cnt == 2)
    {
      avgMv[0] >>= 1;
      avgMv[1] >>= 1;
      avgMv[2] >>= 1;

      gpmAffMrgCtx.interDirNeighbours[gpmAffMrgCtx.numValidMergeCand] = 1;

      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][0][0].setMvField(avgMv[0], firstAvailRefIdx);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][1][0].setMvField(avgMv[1], firstAvailRefIdx);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][2][0].setMvField(avgMv[2], firstAvailRefIdx);

      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][0][1].setMvField(Mv(0, 0), NOT_VALID);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][1][1].setMvField(Mv(0, 0), NOT_VALID);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][2][1].setMvField(Mv(0, 0), NOT_VALID);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
      gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
      gpmAffMrgCtx.setDefaultLICParamToCtx(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
      gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
      if (!gpmAffMrgCtx.xCheckSimilarMotion(gpmAffMrgCtx.numValidMergeCand))
      {
        gpmAffMrgCtx.numValidMergeCand++;
      }
      if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }

    // add one L1 cand by averaging the first two available L1 candidates
    cnt = 0;
    firstAvailRefIdx = -1;
    avgMv[0].setZero();
    avgMv[1].setZero();
    avgMv[2].setZero();
    for (int i = 0; i < gpmAffMrgCtx.numValidMergeCand; i++)
    {
      if (cnt == 2)
      {
        break;
      }
      if (gpmAffMrgCtx.interDirNeighbours[i] == 2)
      {
        avgMv[0] += gpmAffMrgCtx.mvFieldNeighbours[i][0][1].mv;
        avgMv[1] += gpmAffMrgCtx.mvFieldNeighbours[i][1][1].mv;
        avgMv[2] += gpmAffMrgCtx.mvFieldNeighbours[i][2][1].mv;

        if (firstAvailRefIdx == -1)
        {
          firstAvailRefIdx = gpmAffMrgCtx.mvFieldNeighbours[i][0][1].refIdx;
        }
        cnt++;
      }
    }
    if (cnt == 2)
    {
      avgMv[0] >>= 1;
      avgMv[1] >>= 1;
      avgMv[2] >>= 1;

      gpmAffMrgCtx.interDirNeighbours[gpmAffMrgCtx.numValidMergeCand] = 2;

      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][0][1].setMvField(avgMv[0], firstAvailRefIdx);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][1][1].setMvField(avgMv[1], firstAvailRefIdx);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][2][1].setMvField(avgMv[2], firstAvailRefIdx);

      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][0][0].setMvField(Mv(0, 0), NOT_VALID);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][1][0].setMvField(Mv(0, 0), NOT_VALID);
      gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][2][0].setMvField(Mv(0, 0), NOT_VALID);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
      gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
      gpmAffMrgCtx.setDefaultLICParamToCtx(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
      gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
      if (!gpmAffMrgCtx.xCheckSimilarMotion(gpmAffMrgCtx.numValidMergeCand))
      {
        gpmAffMrgCtx.numValidMergeCand++;
      }

      if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }
  }

  if (gpmAffMrgCtx.numValidMergeCand < maxNumGeoMergeCand)
  {
    const Slice& slice = *pu.cs->slice;
    int     iNumRefIdx = std::min(slice.getNumRefIdx(REF_PIC_LIST_0), slice.getNumRefIdx(REF_PIC_LIST_1));

    int r = 0;
    int refcnt = 0;

    for (int32_t i = gpmAffMrgCtx.numValidMergeCand; i < maxNumGeoMergeCand && (gpmAffMrgCtx.numValidMergeCand < maxNumGeoMergeCand); i++) // to check gcc warning
    {
      int parity = i & 1;

      gpmAffMrgCtx.interDirNeighbours[gpmAffMrgCtx.numValidMergeCand] = 1 + parity;

      for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
      {
        gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][cpmvIdx][ parity].setMvField(Mv(0, 0),  r);
        gpmAffMrgCtx.mvFieldNeighbours[gpmAffMrgCtx.numValidMergeCand][cpmvIdx][!parity].setMvField(Mv(0, 0), -1);
      }

      if (refcnt == iNumRefIdx - 1)
      {
        r = 0;
      }
      else
      {
        ++r;
        ++refcnt;
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if INTER_LIC
      gpmAffMrgCtx.licFlags[gpmAffMrgCtx.numValidMergeCand] = false;
      gpmAffMrgCtx.setDefaultLICParamToCtx(gpmAffMrgCtx.numValidMergeCand);
#if JVET_AG0276_NLIC
      gpmAffMrgCtx.altLMParaNeighbours[gpmAffMrgCtx.numValidMergeCand].resetAltLinearModel();
#endif
#endif
#endif
      gpmAffMrgCtx.numValidMergeCand++;

      if (gpmAffMrgCtx.numValidMergeCand == maxNumGeoMergeCand)
      {
        return;
      }
    }
  }
}
#endif

#if EIP
bool PU::isEIP(const PredictionUnit& pu, const ChannelType& chType)
{
  return pu.cu->eipFlag && chType == ChannelType::LUMA;
}

Position getRecoLinesEIP(const CodingUnit& cu, const ComponentID compId)
{
  const int numRecoLines = std::min<int>(std::min(cu.blocks[compId].width, cu.blocks[compId].height), MAX_EIP_DERIVED_SIZE);
  const int left = std::min(cu.blocks[compId].y - EIP_FILTER_SIZE, numRecoLines);
  const int above = std::min(cu.blocks[compId].x - EIP_FILTER_SIZE, numRecoLines);
  CHECK(above < 1 || left < 1, "no reconstruction lines above or left.");

  return Position(above, left);
}

bool getAllowedEip(const CodingUnit& cu, const ComponentID compId)
{
  if (!cu.cs->sps->getUseEip())
  {
    return false;
  }

  const uint32_t width = cu.blocks[compId].width;
  const uint32_t height = cu.blocks[compId].height;

  if (width > MAX_EIP_SIZE || height > MAX_EIP_SIZE)
  {
    return false;
  }

  if (cu.blocks[compId].area() < 64)
  {
    return false;
  }

  const int numAboveAvail = cu.blocks[compId].y;
  const int numLeftAvail = cu.blocks[compId].x;
  const int numRecoLines = std::min<int>(std::min(cu.blocks[compId].width, cu.blocks[compId].height), MAX_EIP_DERIVED_SIZE);
  const int tplSize = numRecoLines + EIP_FILTER_SIZE;
  if(numAboveAvail < tplSize || numLeftAvail < tplSize)
  {
    return false;
  }

  return true;
}

bool getAllowedEipMerge(const CodingUnit& cu, const ComponentID compId)
{
  if (!cu.cs->sps->getUseEip())
  {
    return false;
  }

  const uint32_t width = cu.blocks[compId].width;
  const uint32_t height = cu.blocks[compId].height;

  if (width > MAX_EIP_SIZE || height > MAX_EIP_SIZE)
  {
    return false;
  }

  const int numAboveAvail = cu.blocks[compId].y;
  const int numLeftAvail = cu.blocks[compId].x;

  if ((numAboveAvail >= (EIP_FILTER_SIZE + EIP_TPL_SIZE)) && (numLeftAvail >= (EIP_FILTER_SIZE + EIP_TPL_SIZE)))
  {
    return true;
  }

  return false;
}

int getAllowedCurEip(const CodingUnit &cu, const ComponentID compId, static_vector<EIPInfo, NUM_DERIVED_EIP>& eipInfoList, bool bMmEip)
{
  const int log2Wm2 = floorLog2(cu.blocks[compId].width)  - 2;
  const int log2Hm2 = floorLog2(cu.blocks[compId].height) - 2;
  if(!bMmEip)
  {
    const int numOfCombEIP[4][4] =
    {
      { 0, 0, 1, 1 },
      { 0, 2, 2, 2 },
      { 1, 2, 3, 3 },
      { 1, 2, 3, 3 },
    };
    for (int i = 0; i < numOfCombEIP[log2Wm2][log2Hm2]; i++)
    {
      eipInfoList.push_back(g_eipInfoLut[log2Wm2][log2Hm2][i]);
    }
  }
  else
  {
    const int numOfCombMmEIP[4][4] =
    {
      { 0, 0, 2, 1 },
      { 0, 3, 3, 3 },
      { 2, 3, 5, 5 },
      { 1, 3, 5, 5 },
    };
    for (int i = 0; i < numOfCombMmEIP[log2Wm2][log2Hm2]; i++)
    {
      EIPInfo mmInfo = g_mmEipInfoLut[log2Wm2][log2Hm2][i];
      eipInfoList.push_back(mmInfo);
    }
  }
  return int(eipInfoList.size());
}


void CU::saveModelsInHEIP(const CodingUnit &cu)
{
  if (!cu.Y().valid())
  {
    return;
  }

  CodingStructure      &cs = *cu.cs;
  if (cu.eipFlag)
  {
#if GDR_ENABLED
    if (cu.cs->sps->getGDREnabledFlag() && cu.cs->isClean(cu.Y().topRight(), ChannelType::LUMA))
    {
      cs.addEipToLut(cs.eipLut.lutEip1, cu.eipModel, -1);
    }

    cs.addEipToLut(cs.eipLut.lutEip0, cu.eipModel, -1);
#else
    cs.addEipToLut(cs.eipLut.lutEip, cu.eipModel, -1);
#endif
  }
}
#endif


#if GPM_EXTENSION
bool PU::gpmMmvdAvail(const PredictionUnit& pu)
{
  if (!pu.cu->slice->getSPS()->getUseGeoMmvd() || !pu.cu->slice->getSPS()->getUseGeo())
  {
    return false;
  }

  return true;
}

Mv PU::getGpmMmvdOffset(const bool extMMVD, const int mmvdIdx)
{
  const int mvShift = MV_FRACTIONAL_BITS_DIFF;
  const int refMvdCands[GPM_MMVD_REFINE_STEP] = { 1 << mvShift , 2 << mvShift , 4 << mvShift , 8 << mvShift , 16 << mvShift , 32 << mvShift, 64 << mvShift, 128 << mvShift };
  const int refExtMvdCands[GPM_EXT_MMVD_REFINE_STEP] = { 1 << mvShift , 2 << mvShift , 4 << mvShift , 8 << mvShift , 12 << mvShift , 16 << mvShift, 24 << mvShift,  32 << mvShift, 64 << mvShift };

  int fPosStep = (extMMVD ? (mmvdIdx >> 3) : (mmvdIdx >> 2));
  int fPosPosition = (extMMVD ? (mmvdIdx - (fPosStep << 3)) : (mmvdIdx - (fPosStep << 2)));
  int offset = (extMMVD ? refExtMvdCands[fPosStep] : refMvdCands[fPosStep]);

  Mv  mvOffset;

  switch (fPosPosition)
  {
  case 0:
    mvOffset = Mv(offset, 0);
    break;
  case 1:
    mvOffset = Mv(-offset, 0);
    break;
  case 2:
    mvOffset = Mv(0, offset);
    break;
  case 3:
    mvOffset = Mv(0, -offset);
    break;
  case 4:
    mvOffset = Mv(offset, offset);
    break;
  case 5:
    mvOffset = Mv(offset, -offset);
    break;
  case 6:
    mvOffset = Mv(-offset, offset);
    break;
  case 7:
    mvOffset = Mv(-offset, -offset);
    break;
  default:
    THROW("invalid fPosPosition in GPM-MMVD");
    break;
  }

  return mvOffset;
}

void PU::getGpmMmvdOffsetBi(PredictionUnit& pu, const int refListIdx0, const int refListIdx1, const Mv& mvOffset, Mv tempMv[NUM_REF_PIC_LIST_01])
{
  if (refListIdx0 >= 0 && refListIdx1 >= 0)
  {
    const int poc0 = pu.cs->slice->getRefPOC(REF_PIC_LIST_0, refListIdx0);
    const int poc1 = pu.cs->slice->getRefPOC(REF_PIC_LIST_1, refListIdx1);
    const int currPoc = pu.cs->slice->getPOC();

    tempMv[0] = mvOffset;

    if ((poc0 - currPoc) == (poc1 - currPoc))
    {
      tempMv[1] = tempMv[0];
    }
    else if (abs(poc1 - currPoc) > abs(poc0 - currPoc))
    {
      const int scale = PU::getDistScaleFactor(currPoc, poc0, currPoc, poc1);
      tempMv[1] = tempMv[0];

      const bool isL0RefLongTerm = pu.cs->slice->getRefPic(REF_PIC_LIST_0, refListIdx0)->longTerm;
      const bool isL1RefLongTerm = pu.cs->slice->getRefPic(REF_PIC_LIST_1, refListIdx1)->longTerm;

      if (isL0RefLongTerm || isL1RefLongTerm)
      {
        if ((poc1 - currPoc) * (poc0 - currPoc) > 0)
        {
          tempMv[0] = tempMv[1];
        }
        else
        {
          tempMv[0].set(-1 * tempMv[1].getHor(), -1 * tempMv[1].getVer());
        }
      }
      else
      {
        tempMv[0] = tempMv[1].getScaledMv(scale);
      }
    }
    else
    {
      const int scale = PU::getDistScaleFactor(currPoc, poc1, currPoc, poc0);
      const bool isL0RefLongTerm = pu.cs->slice->getRefPic(REF_PIC_LIST_0, refListIdx0)->longTerm;
      const bool isL1RefLongTerm = pu.cs->slice->getRefPic(REF_PIC_LIST_1, refListIdx1)->longTerm;
      if (isL0RefLongTerm || isL1RefLongTerm)
      {
        if ((poc1 - currPoc) * (poc0 - currPoc) > 0)
        {
          tempMv[1] = tempMv[0];
        }
        else
        {
          tempMv[1].set(-1 * tempMv[0].getHor(), -1 * tempMv[0].getVer());
        }
      }
      else
      {
        tempMv[1] = tempMv[0].getScaledMv(scale);
      }
    }
  }
  else
  {
    THROW("function PU::getGpmMmvdOffsetBi() is intended for bi-prediction ");
  }
}
#endif

#if JVET_AK0065_TALF && !ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
uint32_t PU::getTMMvdThreshold(const PredictionUnit& pu)
{
  uint32_t numPixels = pu.lwidth() * pu.lheight();
  if (numPixels < 64)
  {
    return 1 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else if (numPixels < 256)
  {
    return 2 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else
  {
    return 4 << MV_FRACTIONAL_BITS_INTERNAL;
  }
}
#endif

bool CU::hasSubCUNonZeroMVd( const CodingUnit& cu )
{
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    return (cu.firstPU->amvpSbTmvpMvdIdx == -1) ? false : true;
  }
#endif
  bool nonZeroMvd = false;

  for( const auto &pu : CU::traversePUs( cu ) )
  {
    if( ( !pu.mergeFlag ) && ( !cu.skip ) )
    {
      if( pu.interDir != 2 /* PRED_L1 */ )
      {
        nonZeroMvd |= pu.mvd[REF_PIC_LIST_0].getHor() != 0;
        nonZeroMvd |= pu.mvd[REF_PIC_LIST_0].getVer() != 0;
      }
      if( pu.interDir != 1 /* PRED_L0 */ )
      {
        if( !pu.cu->cs->picHeader->getMvdL1ZeroFlag() || pu.interDir != 3 /* PRED_BI */ )
        {
          nonZeroMvd |= pu.mvd[REF_PIC_LIST_1].getHor() != 0;
          nonZeroMvd |= pu.mvd[REF_PIC_LIST_1].getVer() != 0;
        }
      }
    }
  }

  return nonZeroMvd;
}

bool CU::hasSubCUNonZeroAffineMVd( const CodingUnit& cu )
{
  bool nonZeroAffineMvd = false;

  if ( !cu.affine || cu.firstPU->mergeFlag )
  {
    return false;
  }

  for ( const auto &pu : CU::traversePUs( cu ) )
  {
    if ( ( !pu.mergeFlag ) && ( !cu.skip ) )
    {
      if ( pu.interDir != 2 /* PRED_L1 */ )
      {
        for (int i = 0; i < cu.getNumAffineMvs(); i++)
        {
          nonZeroAffineMvd |= pu.mvdAffi[REF_PIC_LIST_0][i].getHor() != 0;
          nonZeroAffineMvd |= pu.mvdAffi[REF_PIC_LIST_0][i].getVer() != 0;
        }
      }

      if ( pu.interDir != 1 /* PRED_L0 */ )
      {
        if ( !pu.cu->cs->picHeader->getMvdL1ZeroFlag() || pu.interDir != 3 /* PRED_BI */ )
        {
          for (int i = 0; i < cu.getNumAffineMvs(); i++)
          {
            nonZeroAffineMvd |= pu.mvdAffi[REF_PIC_LIST_1][i].getHor() != 0;
            nonZeroAffineMvd |= pu.mvdAffi[REF_PIC_LIST_1][i].getVer() != 0;
          }
        }
      }
    }
  }

  return nonZeroAffineMvd;
}

uint8_t CU::getSbtInfo( uint8_t idx, uint8_t pos )
{
  return ( pos << 4 ) + ( idx << 0 );
}

uint8_t CU::getSbtIdx( const uint8_t sbtInfo )
{
  return ( sbtInfo >> 0 ) & 0xf;
}

uint8_t CU::getSbtPos( const uint8_t sbtInfo )
{
  return ( sbtInfo >> 4 ) & 0x3;
}

uint8_t CU::getSbtMode( uint8_t sbtIdx, uint8_t sbtPos )
{
  uint8_t sbtMode = 0;
  switch( sbtIdx )
  {
  case SBT_VER_HALF: sbtMode = sbtPos + SBT_VER_H0;  break;
  case SBT_HOR_HALF: sbtMode = sbtPos + SBT_HOR_H0;  break;
  case SBT_VER_QUAD: sbtMode = sbtPos + SBT_VER_Q0;  break;
  case SBT_HOR_QUAD: sbtMode = sbtPos + SBT_HOR_Q0;  break;
#if JVET_AJ0260_SBT_CORNER_MODE
  case SBT_QUAD:     sbtMode = sbtPos + SBT_Q0;  break;
  case SBT_QUARTER:  sbtMode = sbtPos + SBT_QT0;  break;
#endif
  default:           THROW( "Wrong case" );
  }

  CHECKD( sbtMode >= NUMBER_SBT_MODE, "Wrong sbtMode" );
  return sbtMode;
}

uint8_t CU::getSbtIdxFromSbtMode( uint8_t sbtMode )
{
  if( sbtMode <= SBT_VER_H1 )
  {
    return SBT_VER_HALF;
  }
  else if( sbtMode <= SBT_HOR_H1 )
  {
    return SBT_HOR_HALF;
  }
  else if( sbtMode <= SBT_VER_Q1 )
  {
    return SBT_VER_QUAD;
  }
  else if( sbtMode <= SBT_HOR_Q1 )
  {
    return SBT_HOR_QUAD;
  }
#if JVET_AJ0260_SBT_CORNER_MODE
  else if( sbtMode <= SBT_Q3 )
  {
    return SBT_QUAD;
  }
  else if( sbtMode <= SBT_QT3 )
  {
    return SBT_QUARTER;
  }
#endif
  else
  {
    THROW( "Wrong case" );
    return 0;
  }
}

uint8_t CU::getSbtPosFromSbtMode( uint8_t sbtMode )
{
  if( sbtMode <= SBT_VER_H1 )
  {
    return sbtMode - SBT_VER_H0;
  }
  else if( sbtMode <= SBT_HOR_H1 )
  {
    return sbtMode - SBT_HOR_H0;
  }
  else if( sbtMode <= SBT_VER_Q1 )
  {
    return sbtMode - SBT_VER_Q0;
  }
  else if( sbtMode <= SBT_HOR_Q1 )
  {
    return sbtMode - SBT_HOR_Q0;
  }
#if JVET_AJ0260_SBT_CORNER_MODE
  else if( sbtMode <= SBT_Q3 )
  {
    return sbtMode - SBT_Q0;
  }
  else if( sbtMode <= SBT_QT3 )
  {
    return sbtMode - SBT_QT0;
  }
#endif
  else
  {
    THROW( "Wrong case" );
    return 0;
  }
}

uint8_t CU::targetSbtAllowed( uint8_t sbtIdx, uint8_t sbtAllowed )
{
  uint8_t val = 0;
  switch( sbtIdx )
  {
  case SBT_VER_HALF: val = ( ( sbtAllowed >> SBT_VER_HALF ) & 0x1 ); break;
  case SBT_HOR_HALF: val = ( ( sbtAllowed >> SBT_HOR_HALF ) & 0x1 ); break;
  case SBT_VER_QUAD: val = ( ( sbtAllowed >> SBT_VER_QUAD ) & 0x1 ); break;
  case SBT_HOR_QUAD: val = ( ( sbtAllowed >> SBT_HOR_QUAD ) & 0x1 ); break;
#if JVET_AJ0260_SBT_CORNER_MODE
  case SBT_QUAD:     val = ( ( sbtAllowed >> SBT_QUAD ) & 0x1 ); break;
  case SBT_QUARTER:  val = ( ( sbtAllowed >> SBT_QUARTER ) & 0x1 ); break;
#endif
  default: THROW("unknown SBT type");
  }
  return val;
}

uint8_t CU::numSbtModeRdo( uint8_t sbtAllowed )
{
  uint8_t num = 0;
  uint8_t sum = 0;
  num = targetSbtAllowed( SBT_VER_HALF, sbtAllowed ) + targetSbtAllowed( SBT_HOR_HALF, sbtAllowed );
  sum += std::min( SBT_NUM_RDO, ( num << 1 ) );

#if JVET_AJ0260_SBT_CORNER_MODE
  num = ( ( targetSbtAllowed( SBT_VER_QUAD, sbtAllowed ) + targetSbtAllowed( SBT_HOR_QUAD, sbtAllowed ) ) << 1 ) + ( CU::targetSbtAllowed( SBT_QUAD, sbtAllowed ) << 2 );
  sum += std::min<uint8_t>( SBT_NUM_RDO, num );

  num = targetSbtAllowed( SBT_QUARTER, sbtAllowed );
  sum += std::min( SBT_NUM_RDO, ( num << 2 ) );
#else
  num = targetSbtAllowed( SBT_VER_QUAD, sbtAllowed ) + targetSbtAllowed( SBT_HOR_QUAD, sbtAllowed );
  sum += std::min( SBT_NUM_RDO, ( num << 1 ) );
#endif
  return sum;
}

bool CU::isSbtMode( const uint8_t sbtInfo )
{
  const uint8_t sbtIdx = getSbtIdx(sbtInfo);
#if JVET_AJ0260_SBT_CORNER_MODE
  return sbtIdx >= SBT_VER_HALF && sbtIdx < NUMBER_SBT_IDX;
#else
  return sbtIdx >= SBT_VER_HALF && sbtIdx <= SBT_HOR_QUAD;
#endif
}

bool CU::isSameSbtSize( const uint8_t sbtInfo1, const uint8_t sbtInfo2 )
{
  const uint8_t sbtIdx1 = getSbtIdxFromSbtMode(sbtInfo1);
  const uint8_t sbtIdx2 = getSbtIdxFromSbtMode(sbtInfo2);
  if( sbtIdx1 == SBT_HOR_HALF || sbtIdx1 == SBT_VER_HALF )
  {
    return sbtIdx2 == SBT_HOR_HALF || sbtIdx2 == SBT_VER_HALF;
  }
#if JVET_AJ0260_SBT_CORNER_MODE
  else if( sbtIdx1 == SBT_VER_QUAD || sbtIdx1 == SBT_HOR_QUAD || sbtIdx1 == SBT_QUAD )
  {
    const bool isSame = sbtIdx2 == SBT_VER_QUAD || sbtIdx2 == SBT_HOR_QUAD || sbtIdx2 == SBT_QUAD;

    return isSame;
  }
  else if( sbtIdx1 == SBT_QUARTER )
  {
    return sbtIdx2 == SBT_QUARTER;
  }
#else
  else if( sbtIdx1 == SBT_HOR_QUAD || sbtIdx1 == SBT_VER_QUAD )
  {
    return sbtIdx2 == SBT_HOR_QUAD || sbtIdx2 == SBT_VER_QUAD;
  }
#endif
  else
  {
    return false;
  }
}

#if JVET_AJ0260_SBT_CORNER_MODE || JVET_AI0050_SBT_LFNST
void CU::getSbtPosAndSize( const CodingUnit& cu, Position& pos, Size& size, uint8_t sbtMode )
{
  switch( sbtMode )
  {
  case SBT_VER_H0: pos = Position( 0, 0 );  size = Size( cu.lwidth() >> 1, cu.lheight() );  break;
  case SBT_VER_H1: pos = Position( cu.lwidth() >> 1, 0 );  size = Size( cu.lwidth() >> 1, cu.lheight() );  break;
  case SBT_HOR_H0: pos = Position( 0, 0 );  size = Size( cu.lwidth(), cu.lheight() >> 1 );  break;
  case SBT_HOR_H1: pos = Position( 0, cu.lheight() >> 1 );  size = Size( cu.lwidth(), cu.lheight() >> 1 );  break;
  case SBT_VER_Q0: pos = Position( 0, 0 );  size = Size( cu.lwidth() >> 2, cu.lheight() );  break;
  case SBT_VER_Q1: pos = Position( ( 3 * cu.lwidth() ) >> 2, 0 );  size = Size( cu.lwidth() >> 2, cu.lheight() );  break;
  case SBT_HOR_Q0: pos = Position( 0, 0 );  size = Size( cu.lwidth(), cu.lheight() >> 2 );  break;
  case SBT_HOR_Q1: pos = Position( 0, ( 3 * cu.lheight() ) >> 2 );  size = Size( cu.lwidth(), cu.lheight() >> 2 );  break;
#if JVET_AJ0260_SBT_CORNER_MODE
  case SBT_Q0:  pos = Position( 0, 0 );  size = Size( cu.lwidth() >> 1, cu.lheight() >> 1 );  break;
  case SBT_Q1:  pos = Position( cu.lwidth() >> 1, 0 );  size = Size( cu.lwidth() >> 1, cu.lheight() >> 1 );  break;
  case SBT_Q2:  pos = Position( 0, cu.lheight() >> 1 );  size = Size( cu.lwidth() >> 1, cu.lheight() >> 1 );  break;
  case SBT_Q3:  pos = Position( cu.lwidth() >> 1, cu.lheight() >> 1 );  size = Size( cu.lwidth() >> 1, cu.lheight() >> 1 );  break;
  case SBT_QT0: pos = Position( 0, 0 );  size = Size( cu.lwidth() >> 2, cu.lheight() >> 2 );  break;
  case SBT_QT1: pos = Position( 3 * cu.lwidth() >> 2, 0 );  size = Size( cu.lwidth() >> 2, cu.lheight() >> 2 );  break;
  case SBT_QT2: pos = Position( 0, 3 * cu.lheight() >> 2 );  size = Size( cu.lwidth() >> 2, cu.lheight() >> 2 );  break;
  case SBT_QT3: pos = Position( 3 * cu.lwidth() >> 2, 3 * cu.lheight() >> 2 );  size = Size( cu.lwidth() >> 2, cu.lheight() >> 2 );  break;
#endif
  default:           THROW( "Wrong case" );
  }
}
#endif

#if JVET_W0119_LFNST_EXTENSION
Size CU::getLfnstSize(const CodingUnit& cu, const ChannelType chType)
{
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  int  chIdx = CS::isDualITree(*cu.cs) && cu.chType == ChannelType::CHROMA ? 1 : 0;
#else
  int  chIdx = cu.isSepTree() && cu.chType == ChannelType::CHROMA ? 1 : 0;
#endif
  return cu.blocks[chIdx].lumaSize();
}
#endif

bool CU::isMinWidthPredEnabledForBlkSize(const int w, const int h)
{
  return ((w == 8 && h > 4) || w == 4);
}
#if MULTI_HYP_PRED
AMVPInfo PU::getMultiHypMVPCandsMerge(PredictionUnit &pu, const RefPicList eRefPicList, const int refIdx)
{
  CHECK(!pu.mergeFlag, "this function is only for merge");

  AMVPInfo amvpInfo;
  PU::fillMvpCand(pu, eRefPicList, refIdx, amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    , nullptr
#endif
    , true
  );

  return amvpInfo;
}

AMVPInfo PU::getMultiHypMVPCandsAMVP(PredictionUnit &pu, const RefPicList eRefPicList, const int refIdx)
{
  CHECK(pu.mergeFlag, "this function is only for AMVP");
  CHECK(pu.interDir != 3, "Multi-Hyp is only allowed for bi-predictive AMVP mode")

  const int refListForAMVP = eRefPicList;
  const int refIdxForAMVP = refIdx;
  AMVPInfo amvpInfo;
  if (pu.cu->affine) // TODO: check performance impact
  {
    AffineAMVPInfo affineAMVPInfo;
    PU::fillAffineMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        nullptr,
#endif
        pu, RefPicList(refListForAMVP), refIdxForAMVP, affineAMVPInfo);
#if JVET_AJ0126_INTER_AMVP_ENHANCEMENT
    amvpInfo.numCand = (affineAMVPInfo.numCand <= AMVP_MAX_NUM_CANDS) ? affineAMVPInfo.numCand : AMVP_MAX_NUM_CANDS;
    for (int i = 0; i < amvpInfo.numCand; i++) 
    {
      amvpInfo.mvCand[i] = affineAMVPInfo.mvCandLT[i];
    }
#else
    amvpInfo.numCand = affineAMVPInfo.numCand;
    memcpy(amvpInfo.mvCand, affineAMVPInfo.mvCandLT, sizeof(amvpInfo.mvCand));
#endif
  }
  else
  {
    PU::fillMvpCand(pu, RefPicList(refListForAMVP), refIdxForAMVP, amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      , nullptr
#endif
      , true
    );
  }

  return amvpInfo;

}

AMVPInfo PU::getMultiHypMVPCands(PredictionUnit &pu, const MultiHypPredictionData &mhData)
{
  CHECK(mhData.isMrg, "mhData is merge mode");
  const auto mhRefIdxForAMVPList = mhData.refIdx;
  const auto &MHRefPics = pu.cs->slice->getMultiHypRefPicList();
  CHECK(MHRefPics.empty(), "Multi Hyp: MHRefPics.empty()");
  CHECK(mhRefIdxForAMVPList >= MHRefPics.size(), "Multi Hyp: mhRefIdxForAMVPList >= MHRefPics.size()");
  const auto eRefPicList = RefPicList(MHRefPics[mhRefIdxForAMVPList].refList);
  const int iRefIdx = MHRefPics[mhRefIdxForAMVPList].refIdx;

  return (pu.mergeFlag ? PU::getMultiHypMVPCandsMerge : PU::getMultiHypMVPCandsAMVP)(pu, eRefPicList, iRefIdx);
}

Mv PU::getMultiHypMVP(PredictionUnit &pu, const MultiHypPredictionData &mhData)
{
  const auto amvpInfo = getMultiHypMVPCands(pu, mhData);
  CHECK(mhData.mvpIdx < 0, "Multi Hyp: mhData.mvpIdx < 0");
  CHECK(mhData.mvpIdx >= amvpInfo.numCand, "Multi Hyp: mhData.mvpIdx >= amvpInfo.numCand");
  const Mv mvp = amvpInfo.mvCand[mhData.mvpIdx];
  return mvp;
}
#endif

bool CU::isBcwIdxCoded( const CodingUnit &cu )
{
  if( cu.cs->sps->getUseBcw() == false )
  {
    CHECK(cu.bcwIdx != BCW_DEFAULT, "Error: cu.bcwIdx != BCW_DEFAULT");
    return false;
  }

  if (CU::isIBC(cu))
  {
    return false;
  }

  if (CU::isIntra(cu) || cu.cs->slice->isInterP())
  {
    return false;
  }

  if( cu.lwidth() * cu.lheight() < BCW_SIZE_CONSTRAINT )
  {
    return false;
  }

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    return false;
  }
#endif

  if( !cu.firstPU->mergeFlag )
  {
#if BCW_LIC_COMBO_OFF && INTER_LIC
    if (cu.licFlag)
    {
      CHECK(cu.bcwIdx != BCW_DEFAULT, "Lic BCW combo should not be allowed!");
      return false;
    }
#endif
    if( cu.firstPU->interDir == 3 )
    {
      const int refIdx0 = cu.firstPU->refIdx[REF_PIC_LIST_0];
      const int refIdx1 = cu.firstPU->refIdx[REF_PIC_LIST_1];

      const WPScalingParam *wp0 = cu.cs->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
      const WPScalingParam *wp1 = cu.cs->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);

      return !(WPScalingParam::isWeighted(wp0) || WPScalingParam::isWeighted(wp1));
    }
  }

  return false;
}

uint8_t CU::getValidBcwIdx( const CodingUnit &cu )
{
  if( cu.firstPU->interDir == 3 && !cu.firstPU->mergeFlag )
  {
    return cu.bcwIdx;
  }
  else if (cu.firstPU->interDir == 3 && cu.firstPU->mergeFlag && cu.firstPU->mergeType == MergeType::DEFAULT_N)
  {
    // This is intended to do nothing here.
  }
  else if (cu.firstPU->mergeFlag && cu.firstPU->mergeType == MergeType::SUBPU_ATMVP)
  {
    CHECK(cu.bcwIdx != BCW_DEFAULT, " cu.bcwIdx != BCW_DEFAULT ");
  }
  else
  {
    CHECK(cu.bcwIdx != BCW_DEFAULT, " cu.bcwIdx != BCW_DEFAULT ");
  }

  return BCW_DEFAULT;
}
#if INTER_LIC
bool CU::isLICFlagPresent(const CodingUnit& cu)
{
  if (!cu.slice->getUseLIC() || CU::isIntra(cu) || cu.geoFlag || cu.firstPU->mergeFlag
#if JVET_AG0098_AMVP_WITH_SBTMVP
     || cu.firstPU->amvpSbTmvpFlag
#endif
#if AMVP_MERGE_MODE && INTER_LIC
     || PU::isAmvpMergeMode(*cu.firstPU)
#endif
     || CU::isIBC(cu) || cu.Y().area() < LIC_MIN_CU_PIXELS)
  {
    return false;
  }

  return true;
}

void PU::spanLicFlags(PredictionUnit &pu, const bool LICFlag)
{
  MotionBuf mb = pu.getMotionBuf();
  MotionInfo *motionInfo = mb.buf;

  for (int y = 0; y < mb.height; y++)
  {
    for (int x = 0; x < mb.width; x++)
    {
      motionInfo[x].usesLIC = LICFlag;
    }
    motionInfo += mb.stride;
  }
}

#endif
bool CU::bdpcmAllowed( const CodingUnit& cu, const ComponentID compID )
{
  SizeType transformSkipMaxSize = 1 << cu.cs->sps->getLog2MaxTransformSkipBlockSize();

  bool bdpcmAllowed = cu.cs->sps->getBDPCMEnabledFlag() && CU::isIntra(cu);
  if (isLuma(compID))
  {
    bdpcmAllowed &= (cu.lwidth() <= transformSkipMaxSize && cu.lheight() <= transformSkipMaxSize);
  }
  else
  {
    bdpcmAllowed &= (cu.chromaSize().width <= transformSkipMaxSize && cu.chromaSize().height <= transformSkipMaxSize)
                    && !cu.colorTransform;
  }
  return bdpcmAllowed;
}

bool CU::isMtsAllowed(const CodingUnit &cu, const ComponentID compID)
{
  SizeType tsMaxSize = 1 << cu.cs->sps->getLog2MaxTransformSkipBlockSize();
#if JVET_AA0133_INTER_MTS_OPT && INTRA_MTS_MAX_SIZE_CFG
  const int maxSize = CU::isIntra(cu) ? cu.cs->sps->getIntraMtsMaxSize() : cu.cs->sps->getInterMtsMaxSize();
#elif INTRA_MTS_MAX_SIZE_CFG
  const int maxSize = CU::isIntra(cu) ? cu.cs->sps->getIntraMtsMaxSize() : MTS_INTER_MAX_CU_SIZE;
#else
  const int maxSize  = CU::isIntra( cu ) ? MTS_INTRA_MAX_CU_SIZE : MTS_INTER_MAX_CU_SIZE;
#endif
  const int cuWidth  = cu.blocks[0].lumaSize().width;
  const int cuHeight = cu.blocks[0].lumaSize().height;
  bool      mtsAllowed = isLuma(cu.chType) && compID == COMPONENT_Y;

  mtsAllowed &= CU::isIntra(cu) ? cu.cs->sps->getExplicitMtsIntraEnabled()
                                : cu.cs->sps->getExplicitMtsInterEnabled() && CU::isInter(cu);
  mtsAllowed &= cuWidth <= maxSize && cuHeight <= maxSize;
  mtsAllowed &= !cu.sbtInfo;
#if INTRA_TMP
#if !JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
  mtsAllowed &= !cu.tmpFlag;
#endif
#endif
  mtsAllowed &= !(cu.bdpcmMode != BdpcmMode::NONE && cuWidth <= tsMaxSize && cuHeight <= tsMaxSize);
#if TIMD
  mtsAllowed &= !cu.timdMrg; // Timd-Mrg CUs inherit transform type from their cands
#endif
  return mtsAllowed;
}

#if JVET_AK0217_INTRA_MTSS
bool CU::isMdirAllowed(const CodingUnit& cu)
{
  int minSize =
#if SGPM
    cu.sgpmFlag ? MIN_SGPM_MTSS_SIZE :
#endif
    MIN_MTSS_SIZE;

  bool mdirAllowed = cu.mipFlag;
#if DIMD
  mdirAllowed |= cu.dimdFlag;
#endif
#if TIMD
  mdirAllowed |= cu.timdFlag;
#endif
#if INTRA_TMP
  mdirAllowed |= cu.tmpFlag;
#endif
#if SGPM
  mdirAllowed |= cu.sgpmFlag;
#endif
#if EIP
  mdirAllowed |= cu.eipFlag;
#endif

  mdirAllowed &= cu.lfnstIdx > 0;
  mdirAllowed &= cu.lwidth() * cu.lheight() >= minSize;

  return mdirAllowed;
}
#endif

#if JVET_AC0105_DIRECTIONAL_PLANAR
bool CU::isDirectionalPlanarAvailable(const CodingUnit &cu)
{
  PredictionUnit *pu = cu.firstPU;
  if (pu->multiRefIdx == 0 && cu.mipFlag == 0 && isLuma(cu.chType)
#if DIMD
    && cu.dimdFlag == 0 
#endif
#if TIMD
    && cu.timdFlag == 0
#endif
    )
  {
    return true;
  }
  return false;
}
#endif
#if ENABLE_OBMC
unsigned int PU::getSameNeigMotion(PredictionUnit &pu, MotionInfo& mi, Position off, int iDir, int& iLength, int iMaxLength, uint8_t checkLevel)
{
  PredictionUnit* tmpPu = nullptr;
#if INTER_LIC || INTRA_OBMC
  PredictionUnit* tmpPu1 = nullptr;
#endif
  Position posNeighborMotion = Position(0, 0);
  const Position  posSubBlock(pu.lumaPos().offset(off));

  const unsigned int  uiMinCUW = pu.cs->pcv->minCUWidth;
  if (iDir == 0)
  {
    posNeighborMotion = posSubBlock.offset(0, -1);
  }
  else if (iDir == 1)
  {
    posNeighborMotion = posSubBlock.offset(-1, 0);
  }
  else
  {
    THROW("iDir not supported");
  }
  tmpPu = pu.cs->getPU(posNeighborMotion, pu.chType);

  //if neighbor pu is not available, return.
  if (!tmpPu)
  {
    return 0;
  }

  mi = tmpPu->getMotionInfo(posNeighborMotion);

  iLength = 1;
#if INTRA_OBMC
  PredictionUnit subPu = pu;
  subPu.UnitArea::operator=(CS::getArea(*pu.cs, UnitArea(pu.chromaFormat, Area(posSubBlock, Size{ uiMinCUW, uiMinCUW })), pu.chType));
  bool validInter = mi.isInter && !mi.isIBCmot;
  bool validBvMode = checkValidBvModeForObmc(subPu, *tmpPu, mi);
  if (validInter || validBvMode) // inter or BV
#else
  if (mi.isInter && !mi.isIBCmot) // inter
#endif
  {
    MotionInfo currMi;
    bool bIsSimilarMV = false;
    if (checkLevel == 0)
    {
      currMi = pu.getMotionInfo(posSubBlock);
      bIsSimilarMV = PU::identicalMvOBMC(currMi, mi, pu.cs->slice->getCheckLDC());
    }

    if (bIsSimilarMV)
    {
      if (mi.interDir == 3 && mi.bcwIdx != currMi.bcwIdx)
      {
        bIsSimilarMV = false;
      }
#if INTER_LIC
      if (bIsSimilarMV)
      {
#if INTRA_OBMC
        if ((!currMi.isIBCmot && (tmpPu->cu->licFlag != pu.cu->licFlag)) || (currMi.isIBCmot && (tmpPu->cu->ibcLicFlag != pu.cu->ibcLicFlag)))
#else
        if (tmpPu->cu->licFlag != pu.cu->licFlag)
#endif
        {
          bIsSimilarMV = false;
        }
#if INTRA_OBMC
        else if (tmpPu->cu->licFlag || tmpPu->cu->ibcLicFlag)
#else
        else if (tmpPu->cu->licFlag)
#endif
        {
          for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
          {
#if GPM_EXTENSION
            if (mi.refIdx[refList] >= 0)
#else
            if (tmpPu->refIdx[refList] >= 0)
#endif
            {
              if (tmpPu->cu->licScale[refList][COMPONENT_Y] != pu.cu->licScale[refList][COMPONENT_Y] || tmpPu->cu->licOffset[refList][COMPONENT_Y] != pu.cu->licOffset[refList][COMPONENT_Y])
              {
                bIsSimilarMV = false;
                break;
              }
            }
          }
        }
      }
#endif
#if (INTRA_OBMC && JVET_AC0112_IBC_LIC) && !INTER_LIC
      if (bIsSimilarMV)
      {
        if (currMi.isIBCmot && (tmpPu->cu->ibcLicFlag != pu.cu->ibcLicFlag))
        {
          bIsSimilarMV = false;
        }
        else if (tmpPu->cu->ibcLicFlag)
        {
          for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
          {
#if GPM_EXTENSION
            if (mi.refIdx[refList] >= 0)
#else
            if (tmpPu->refIdx[refList] >= 0)
#endif
            {
              if (tmpPu->cu->licScale[refList][COMPONENT_Y] != pu.cu->licScale[refList][COMPONENT_Y] || tmpPu->cu->licOffset[refList][COMPONENT_Y] != pu.cu->licOffset[refList][COMPONENT_Y])
              {
                bIsSimilarMV = false;
                break;
              }
            }
          }
        }
      }
#endif
    }
#if JVET_AG0276_NLIC
    if (bIsSimilarMV)
    {
      if (tmpPu->cu->altLMFlag != pu.cu->altLMFlag)
      {
        bIsSimilarMV = false;
      }
      else if (tmpPu->cu->altLMFlag)
      {
        if (tmpPu->cu->secAltLMParaUnit.scale[0] != pu.cu->altLMParaUnit.scale[0] || tmpPu->cu->secAltLMParaUnit.offset[0] != pu.cu->altLMParaUnit.offset[0])
        {
          bIsSimilarMV = false;
        }
      }
    }
#endif
    for (unsigned int idx = 1; idx < iMaxLength; idx++)
    {
      if (iDir == 0)//top
      {
        posNeighborMotion = posSubBlock.offset(idx*uiMinCUW, -1);
      }
      else//left
      {
        posNeighborMotion = posSubBlock.offset(-1, idx*uiMinCUW);
      }
#if INTER_LIC || INTRA_OBMC
      tmpPu1 = pu.cs->getPU(posNeighborMotion, pu.chType);
      MotionInfo miNeigh = tmpPu1->getMotionInfo(posNeighborMotion);
#else
      tmpPu = pu.cs->getPU(posNeighborMotion, pu.chType);
      MotionInfo miNeigh = tmpPu->getMotionInfo(posNeighborMotion);
#endif

      bool       bSameMv = true;
#if INTER_LIC || INTRA_OBMC
#if INTRA_OBMC
      if (iDir == 0)
      {
        subPu.Y().width += uiMinCUW;
      }
      else
      {
        subPu.Y().height += uiMinCUW;
      }
      bool invalidBvMode = miNeigh.isIBCmot && !checkValidBvModeForObmc(subPu, *tmpPu1, miNeigh);
      if (mi.interDir != miNeigh.interDir || mi.isIBCmot != miNeigh.isIBCmot || !miNeigh.isInter || invalidBvMode)
#else
      if (mi.interDir != miNeigh.interDir || miNeigh.isIBCmot || !miNeigh.isInter)
#endif
#else
      if (mi.interDir != miNeigh.interDir || miNeigh.isIBCmot)
#endif
      {
        bSameMv = false;
      }
      else
      {
        for (unsigned int iRefList = 0; iRefList < 2; iRefList++)
        {
          if (miNeigh.interDir & (1 << iRefList))
          {
            if (!(miNeigh.mv[iRefList] == mi.mv[iRefList] && miNeigh.refIdx[iRefList] == mi.refIdx[iRefList]))
            {
              bSameMv = false; break;
            }
          }
        }

          if (bSameMv)
          {
            if (mi.interDir == 3 && miNeigh.bcwIdx != mi.bcwIdx)
            {
              bSameMv = false;
            }
#if INTER_LIC
            if (bSameMv)
            {
#if INTRA_OBMC
              if ((!currMi.isIBCmot && (tmpPu1->cu->licFlag != tmpPu->cu->licFlag)) || (currMi.isIBCmot && (tmpPu1->cu->ibcLicFlag != tmpPu->cu->ibcLicFlag)))
#else
              if (tmpPu1->cu->licFlag != tmpPu->cu->licFlag)
#endif
              {
                bSameMv = false;
              }
#if INTRA_OBMC
              else if (tmpPu1->cu->licFlag || tmpPu1->cu->ibcLicFlag)
#else
              else if (tmpPu1->cu->licFlag)
#endif
              {
                for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
                {
#if GPM_EXTENSION
                  if (miNeigh.refIdx[refList] >= 0)
#else
                  if (tmpPu1->refIdx[refList] >= 0)
#endif
                  {
                    if (tmpPu1->cu->licScale[refList][COMPONENT_Y] != tmpPu->cu->licScale[refList][COMPONENT_Y] || tmpPu1->cu->licOffset[refList][COMPONENT_Y] != tmpPu->cu->licOffset[refList][COMPONENT_Y])
                    {
                      bSameMv = false;
                      break;
                    }
                  }
                }
              }
            }
#endif
#if (INTRA_OBMC && JVET_AC0112_IBC_LIC) && !INTER_LIC
            if (bSameMv)
            {
              if (currMi.isIBCmot && (tmpPu1->cu->ibcLicFlag != tmpPu->cu->ibcLicFlag))
              {
                bSameMv = false;
              }
              else if (tmpPu1->cu->ibcLicFlag)
              {
                for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
                {
#if GPM_EXTENSION
                  if (miNeigh.refIdx[refList] >= 0)
#else
                  if (tmpPu1->refIdx[refList] >= 0)
#endif
                  {
                    if (tmpPu1->cu->licScale[refList][COMPONENT_Y] != tmpPu->cu->licScale[refList][COMPONENT_Y] || tmpPu1->cu->licOffset[refList][COMPONENT_Y] != tmpPu->cu->licOffset[refList][COMPONENT_Y])
                    {
                      bSameMv = false;
                      break;
                    }
                  }
                }
              }
            }
#endif
          }
#if JVET_AG0276_NLIC
          if (bSameMv)
          {
            if (tmpPu1->cu->altLMFlag != tmpPu->cu->altLMFlag)
            {
              bSameMv = false;
            }
            else if (tmpPu1->cu->altLMFlag)
            {
              if (tmpPu1->cu->secAltLMParaUnit.scale[0] != tmpPu->cu->secAltLMParaUnit.scale[0] || tmpPu1->cu->secAltLMParaUnit.offset[0] != tmpPu->cu->secAltLMParaUnit.offset[0])
              {
                bSameMv = false;
              }
            }
          }
#endif
      }
#if INTER_LIC
      if (bSameMv && (checkLevel == 0))
      {
        Position  posSubBlock1;
        if (iDir == 0)//top
        {
          posSubBlock1 = posSubBlock.offset(idx*uiMinCUW, 0);
        }
        else//left
        {
          posSubBlock1 = posSubBlock.offset(0, idx*uiMinCUW);
        }

        MotionInfo currMi1 = pu.getMotionInfo(posSubBlock1);
#if INTRA_OBMC
        CHECK(!currMi1.isInter, "!currMi1.isInter");
#else
        CHECK(currMi1.isIBCmot || !currMi1.isInter, "currMi1.isIBCmot || !currMi1.isInter");
#endif
        if (currMi.interDir != currMi1.interDir)
        {
          bSameMv = false;
        }
        else
        {
          for (unsigned int iRefList = 0; iRefList < 2; iRefList++)
          {
            if (currMi1.interDir & (1 << iRefList))
            {
              if (!(currMi1.mv[iRefList] == currMi.mv[iRefList] && currMi1.refIdx[iRefList] == currMi.refIdx[iRefList]))
              {
                bSameMv = false;
                break;
              }
            }
          }
        }
      }
#endif
      if (bSameMv)
      {
        iLength++;
      }
      else
      {
        break;
      }
    }
    return 2 + bIsSimilarMV; // 2: not skip; 3: skip
  }
  else             // intra
  {
      for (unsigned int idx = 1; idx < iMaxLength; idx++)
      {
        if (iDir == 0)
        {
          posNeighborMotion = posSubBlock.offset(idx*uiMinCUW, -1);
        }
        else
        {
          posNeighborMotion = posSubBlock.offset(-1, idx*uiMinCUW);
        }
        tmpPu = pu.cs->getPU(posNeighborMotion, pu.chType);
#if INTRA_OBMC
        if (iDir == 0)
        {
          subPu.Y().width += uiMinCUW;
        }
        else
        {
          subPu.Y().height += uiMinCUW;
        }
        const MotionInfo& miNeigh = tmpPu->getMotionInfo(posNeighborMotion);
        bool invalidBvMode = miNeigh.isIBCmot && !checkValidBvModeForObmc(subPu, *tmpPu, miNeigh);
        if (!miNeigh.isInter || invalidBvMode)
#else
        if (!tmpPu->getMotionInfo(posNeighborMotion).isInter || tmpPu->getMotionInfo(posNeighborMotion).isIBCmot)
#endif
        {
          iLength++;
        }
        else
        {
          break;
        }
      }
    return 1;
  }
}

bool PU::identicalMvOBMC(MotionInfo curMI, MotionInfo neighMI, bool bLD)
{
  if (curMI.interDir != neighMI.interDir)
  {
    return false;
  }
  else
  {
    for (int i = 0; i < 2; i++)
    {
      if (curMI.refIdx[i] != -1)
      {
        if (!(curMI.mv[i] == neighMI.mv[i] && curMI.refIdx[i] == neighMI.refIdx[i]))
        {
          return false;
        }
      }
    }
    return true;
  }
}

bool PU::getNeighborMotion(PredictionUnit& pu, MotionInfo& currMotion, MotionInfo& mi, Position posNeighborMotion)
{
  mi = pu.getMotionInfo(posNeighborMotion);
  if (mi.interDir)
  {
    if (mi.interDir != currMotion.interDir)
    {
      return true;
    }
    else
    {
      for (uint32_t iRefList = 0; iRefList < 2; iRefList++)
      {
        if (currMotion.interDir & (1 << iRefList))
        {
          Mv mvd = currMotion.mv[iRefList] - mi.mv[iRefList];

          if (!(mvd.getAbsHor() < 1 && mvd.getAbsVer() < 1 && currMotion.refIdx[iRefList] == mi.refIdx[iRefList]))
          {
            return true;
          }
        }
      }
      return false;
    }
  }
  else
  {
    return false;
  }
}

#if OBMC_MVD_BASED_SPEED_UP
void PU::nbrDisableOnThr(MotionInfo currMi, MotionInfo neighMi, bool& isNbrAvail, int minThr
#if OBMC_MI_BASED_BEST_NBR
                         ,
                         int& mvdSum
#endif
)
{
  if (neighMi.interDir == currMi.interDir)
  {
    int sum = 0;

    for (uint32_t iRefList = 0; iRefList < 2; iRefList++)
    {
      if (currMi.interDir & (1 << iRefList))
      {
        Mv mvd = neighMi.mv[iRefList] - currMi.mv[iRefList];

        sum += abs(mvd.getHor()) + abs(mvd.getVer());
      }
    }

#if OBMC_MI_BASED_BEST_NBR
    mvdSum = sum;
#endif
    isNbrAvail &= (currMi.interDir == 3) ? (sum > (minThr << 1)) : (sum > minThr);
  }
}
#endif

#if OBMC_MI_BASED_BEST_NBR
void PU::getPrunedNbrList(MotionInfo& currMi, MotionInfo* NeighMi, int* mvdSum, std::vector<bool>& nbrAvailBefore,
                          std::vector<bool>& nbrAvailAfter)
{
  int  bestSimNbrId     = -1;
  int  bestNbrSumAbsMvd = -1;
  bool isBestNbrFound   = false;

  for (auto nbId = 0; nbId < 4; nbId++)
  {
    if (nbrAvailBefore[nbId])
    {
      if (NeighMi[nbId].interDir != currMi.interDir)
      {
        nbrAvailAfter[nbId] = true;
        isBestNbrFound      = true;
        break;
      }
    }
  }

  if (!isBestNbrFound)
  {
    for (auto nbId = 0; nbId < 4; nbId++)
    {
      if (nbrAvailBefore[nbId])
      {
        bool refIdxMatch = true;

        for (uint32_t iRefList = 0; iRefList < 2; iRefList++)
        {
          if (currMi.interDir & (1 << iRefList))
          {
            refIdxMatch &= NeighMi[nbId].refIdx[iRefList] == currMi.refIdx[iRefList];
          }
        }

        if (!refIdxMatch)
        {
          nbrAvailAfter[nbId] = true;
          isBestNbrFound      = true;
          break;
        }
      }
    }
  }

  if (!isBestNbrFound)
  {
    bestNbrSumAbsMvd = -1;
    bestSimNbrId     = -1;

    /* Search for best nbr mvd in available list */
    for (auto nbId = 0; nbId < 4; nbId++)
    {
      if (nbrAvailBefore[nbId])
      {
        if (mvdSum[nbId] > bestNbrSumAbsMvd)
        {
          bestNbrSumAbsMvd = mvdSum[nbId];
          bestSimNbrId     = nbId;
        }
      }
    }

    if (bestSimNbrId != -1)
    {
      nbrAvailAfter[bestSimNbrId] = true;
      isBestNbrFound              = true;
    }
  }
}
#endif
#endif

bool CU::isLfnstEnabled(const CodingUnit& cu)
{
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  bool spsIntraLfnstEnabled = ((cu.slice->getSliceType() == I_SLICE && cu.cs->sps->getUseIntraLfnstISlice()) ||
                               (cu.slice->getSliceType() != I_SLICE && cu.cs->sps->getUseIntraLfnstPBSlice()));
  return ((spsIntraLfnstEnabled && CU::isIntra(cu)) || (cu.cs->sps->getUseInterLfnst() && CU::isInter(cu)));
  bool lfnstEnabled = CU::isIntra(cu) && spsIntraLfnstEnabled;
#else
  bool lfnstEnabled = CU::isIntra(cu) && cu.cs->sps->getUseLfnst();
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  lfnstEnabled |= CU::isInter(cu) && cu.cs->sps->getUseInterLfnst();
#else
  lfnstEnabled |= CU::isInter(cu) && cu.cs->sps->getUseLfnst();
#endif
#endif
  return lfnstEnabled;
}

bool CU::isLmcsEnabled(const CodingUnit& cu, ComponentID compID, bool ctuFlag)
{
  bool lmcsEnable = cu.cs->picHeader->getLmcsEnabledFlag() && ctuFlag && isLuma(compID) && !cu.firstPU->ciipFlag && !CU::isIBC(cu);
#if GPM_EXTENSION
  lmcsEnable = lmcsEnable && !cu.firstPU->gpmIntraFlag;
#endif
  return lmcsEnable;
}

// TU tools

bool TU::isNonTransformedResidualRotated(const TransformUnit &tu, const ComponentID &compID)
{
  return tu.cs->sps->getSpsRangeExtension().getTransformSkipRotationEnabledFlag() && tu.blocks[compID].width == 4
         && CU::isIntra(*tu.cu);
}

bool TU::getCbf( const TransformUnit &tu, const ComponentID &compID )
{
  return getCbfAtDepth( tu, compID, tu.depth );
}

bool TU::getCbfAtDepth(const TransformUnit &tu, const ComponentID &compID, const unsigned &depth)
{
  if( !tu.blocks[compID].valid() )
  {
    CHECK(tu.cbf[compID] != 0, "cbf must be 0 if the component is not available");
  }
  return ((tu.cbf[compID] >> depth) & 1) == 1;
}

void TU::setCbfAtDepth(TransformUnit &tu, const ComponentID &compID, const unsigned &depth, const bool &cbf)
{
  // first clear the CBF at the depth
  tu.cbf[compID] &= ~(1  << depth);
  // then set the CBF
  tu.cbf[compID] |= ((cbf ? 1 : 0) << depth);
}

bool TU::isTSAllowed(const TransformUnit &tu, const ComponentID compID)
{
  const int maxSize = tu.cs->sps->getLog2MaxTransformSkipBlockSize();

  bool tsAllowed = tu.cs->sps->getTransformSkipEnabledFlag();
  SizeType transformSkipMaxSize = 1 << maxSize;
  tsAllowed &= tu.cu->getBdpcmMode(compID) == BdpcmMode::NONE;
  tsAllowed &= tu.blocks[compID].width <= transformSkipMaxSize && tu.blocks[compID].height <= transformSkipMaxSize;
  tsAllowed &= !tu.cu->sbtInfo;
#if TIMD
  tsAllowed &= !tu.cu->timdMrg;
#endif

  return tsAllowed;
}
int TU::getICTMode( const TransformUnit& tu, int jointCbCr )
{
  if( jointCbCr < 0 )
  {
    jointCbCr = tu.jointCbCr;
  }
  return g_ictModes[ tu.cs->picHeader->getJointCbCrSignFlag() ][ jointCbCr ];
}

#if SIGN_PREDICTION
bool TU::getDelayedSignCoding( const TransformUnit &tu, const ComponentID compID )
{
  const uint32_t maxSize = CU::isIntra( *tu.cu ) ? SIGN_PRED_MAX_BS_INTRA : SIGN_PRED_MAX_BS_INTER;

  const uint32_t width = tu.blocks[compID].width;
  const uint32_t height = tu.blocks[compID].height;
  if( tu.cs->sps->getNumPredSigns() <= 0 || tu.mtsIdx[compID] == MtsType::SKIP )
  {
    return false;
  }

  if( width < 4 || height < 4 || width > maxSize || height > maxSize )
  {
    return false;
  }
  return true;
}

bool TU::getUseSignPred( const TransformUnit &tu, const ComponentID compID )
{
#if JVET_Y0141_SIGN_PRED_IMPROVE
#if INTRA_TMP
  return TU::getDelayedSignCoding( tu, compID ) && (!tu.cu->lfnstIdx || !tu.cu->tmpFlag); // GV: IntraTMP+LFNST does not show gain
#else
  return TU::getDelayedSignCoding( tu, compID );
#endif
#else
  return TU::getDelayedSignCoding( tu, compID ) && !tu.cu->lfnstIdx;
#endif
}

void TU::predBorderResi( const Position blkPos, const CPelBuf &recoBuf, const CPelBuf &predBuf, const ComponentID compID,
                         const uint32_t uiWidth, const uint32_t uiHeight, Pel *predResiBorder, const Pel defaultPel )
{
  Pel r1, r2, p0;

  const Pel *pReco1, *pReco2, *pPred0;

  const Pel *pReco = recoBuf.buf;
  const Pel *pPred = predBuf.buf;
  ptrdiff_t strideReco = recoBuf.stride;
  ptrdiff_t stridePred = predBuf.stride;

  const bool useLeft = blkPos.x != 0 || blkPos.y == 0;
  const bool useTop  = blkPos.y != 0 || blkPos.x == 0;

  if (useTop)
  {
    if( blkPos.y )
    {
      pReco1 = pReco - strideReco;
      pReco2 = pReco - 2 * strideReco;
      pPred0 = pPred;
      for( int32_t x = 0; x < uiWidth; x++ )
      {
        p0 = pPred0[x];
        r1 = pReco1[x];
        r2 = pReco2[x];
        predResiBorder[uiHeight + x] = ( ( r1 << 1 ) - r2 - p0 );
      }
    }
    else
    {
      for( int32_t x = 0; x < uiWidth; x++ )
      {
        predResiBorder[uiHeight + x] = defaultPel - pPred[x];
      }
    }
  }
  if (useLeft)
  {
    if( blkPos.x )
    {
      pReco1 = pReco - 1;
      pReco2 = pReco - 2;
      pPred0 = pPred;
      for( int32_t y = 0; y < uiHeight; y++ )
      {
        p0 = pPred0[0];
        r1 = pReco1[0];
        r2 = pReco2[0];
        predResiBorder[uiHeight - 1 - y] = ( ( r1 << 1 ) - r2 - p0 );
        pReco1 += strideReco;
        pReco2 += strideReco;
        pPred0 += stridePred;
      }
    }
    else
    {
      for( int32_t y = 0; y < uiHeight; y++ )
      {
        predResiBorder[uiHeight - 1 - y] = defaultPel - pPred[0];
        pPred += stridePred;
      }
    }
  }
}
#endif

bool TU::needsSqrt2Scale( const TransformUnit &tu, const ComponentID &compID )
{
  const Size &size=tu.blocks[compID];
  const bool  isTransformSkip = tu.mtsIdx[compID] == MtsType::SKIP;
  return (!isTransformSkip) && (((floorLog2(size.width) + floorLog2(size.height)) & 1) == 1);
}

bool TU::needsBlockSizeTrafoScale( const TransformUnit &tu, const ComponentID &compID )
{
  return needsSqrt2Scale( tu, compID ) || isNonLog2BlockSize( tu.blocks[compID] );
}

TransformUnit* TU::getPrevTU( const TransformUnit &tu, const ComponentID compID )
{
  TransformUnit* prevTU = tu.prev;

  if( prevTU != nullptr && ( prevTU->cu != tu.cu || !prevTU->blocks[compID].valid() ) )
  {
    prevTU = nullptr;
  }

  return prevTU;
}

bool TU::getPrevTuCbfAtDepth( const TransformUnit &currentTu, const ComponentID compID, const int trDepth )
{
  const TransformUnit* prevTU = getPrevTU( currentTu, compID );
  return ( prevTU != nullptr ) ? TU::getCbfAtDepth( *prevTU, compID, trDepth ) : false;
}

bool TU::isLfnstAppliedToComponent(const TransformUnit& tu, const ComponentID compID)
{
  const uint8_t lfnstIdx = tu.cu->lfnstIdx;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  return lfnstIdx && tu.mtsIdx[compID] != MtsType::SKIP && (CS::isDualITree(*tu.cs) ? true : isLuma(compID));
#else
  return lfnstIdx && tu.mtsIdx[compID] != MtsType::SKIP && (tu.cu->isSepTree() ? true : isLuma(compID));
#endif
}

void TU::setMtsLfnstParameters(TransformUnit& tu, const ComponentID compID, MtsType mtsIdx)
{
#if JVET_AG0061_INTER_LFNST_NSPT
  tu.mtsIdx[compID] = mtsIdx < MtsType::MTS_NUM ? mtsIdx : MtsType::DCT2_DCT2;
#if JVET_AI0050_INTER_MTSS
  tu.lfnstIntra[compID] = 0;
  if (mtsIdx >= MtsType::LFNST_SET1_IDX0)
  {
    tu.lfnstIdx[compID]   = mtsIdx - MtsType::LFNST_SET1_IDX0 + 1;
    tu.lfnstIntra[compID] = 1;
  } 
  else
#endif
  if (mtsIdx >= MtsType::LFNST_SET0_IDX0) 
  {
    tu.lfnstIdx[compID]   = mtsIdx - MtsType::LFNST_SET0_IDX0 + 1;
  }
  else
  {
    tu.lfnstIdx[compID]   = 0;
  }
#if JVET_AI0050_SBT_LFNST
  if ((compID == COMPONENT_Y && !tu.cu->sbtInfo) || (!tu.noResidual && compID == COMPONENT_Y && tu.cu->sbtInfo))
#else
  if (compID == COMPONENT_Y)
#endif
  {
    tu.cu->lfnstIdx = tu.lfnstIdx[compID];
#if JVET_AI0050_INTER_MTSS
    tu.cu->lfnstIntra = tu.lfnstIntra[compID];
#endif
  }
#else
  tu.mtsIdx[compID] = mtsIdx;
#endif
}
#if INTER_CCCM
bool TU::interCccmAllowed(const TransformUnit& tu)
{
  if (tu.cu->colorTransform)
  {
    return false;
  }
  if (!CU::interCccmSearchAllowed(*tu.cu))
  {
    return false;
  }
  if (!TU::getCbf(tu, COMPONENT_Y))
  {
    return false;
  }
  return true;
}
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
std::pair<uint32_t, uint32_t>
#else
uint32_t
#endif
TU::getFinalIntraModeForTransform( const TransformUnit &tu, const ComponentID compID
#if JVET_AK0217_INTRA_MTSS
  , bool& secondGroup
#endif
)
{
  const CompArea&       area      = tu.blocks[compID];
  [[maybe_unused]] const CodingUnit& cu = *tu.cu;
  const PredictionUnit& pu        = *tu.cs->getPU(area.pos(), toChannelType(compID));
  uint32_t              intraMode = PU::getFinalIntraMode(pu, toChannelType(compID));
#if JVET_AC0105_DIRECTIONAL_PLANAR
  if (compID == COMPONENT_Y && intraMode == PLANAR_IDX)
  {
    if (cu.plIdx == PlanarMode::PLANAR_VER)
    {
      intraMode = HOR_IDX;
    }
    else if (cu.plIdx == PlanarMode::PLANAR_HOR)
    {
      intraMode = VER_IDX;
    }
  }
#endif

#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  uint32_t secondIntraMode = NOT_VALID; // derivation is shared between IntraMTSS and ImplicitMTSExt
  const bool deriveSecondMode = false
#if JVET_AK0217_INTRA_MTSS
    || tu.mdirIdx[compID] != 0
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    || (tu.cs->sps->getImplicitMtsIntraEnabled() && !cu.lfnstIdx)
#endif
    ;
#endif
#if JVET_AK0217_INTRA_MTSS
  secondGroup = false;
#endif

#if TIMD
  if( isChroma(compID) && PU::isLMCMode( pu.intraDir[ toChannelType( compID ) ] ) )
#else
  if( PU::isLMCMode( pu.intraDir[ toChannelType( compID ) ] ) )
#endif
  {
#if JVET_AK0064_CCP_LFNST_NSPT
    intraMode = cu.ccpChromaDimdMode[tu.jointCbCr];
#else
    intraMode = PU::getCoLocatedIntraLumaMode(pu);
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (intraMode == PNN_IDX)
    {
#if JVET_AH0136_CHROMA_REORDERING
      intraMode = PU::getCoLocatedIdxRepresentationPnn(pu);
#else
      intraMode = PLANAR_IDX;// PU::getCoLocatedIdxRepresentationPnn(pu);
#endif
    }
#endif
  }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  else if (intraMode == PNN_IDX)
  {
    const ComponentID compIdEffective = !isLuma(compID) && tu.jointCbCr ? COMPONENT_Cb : compID;
    intraMode = tu.cs->getPU(area.pos(), toChannelType(compIdEffective))->cu->indicesRepresentationPnn[compIdEffective][0];
    if (isLuma(compID) && isAllowedMultiple(area.width, area.height) && cu.lfnstSecFlag)
    {
      intraMode = tu.cs->getPU(area.pos(), ChannelType::LUMA)->cu->indicesRepresentationPnn[compIdEffective][0] == PLANAR_IDX ? tu.cs->getPU(area.pos(), ChannelType::LUMA)->cu->indicesRepresentationPnn[compIdEffective][1] : PLANAR_IDX;
    }
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (deriveSecondMode)
    {
      secondIntraMode = cu.indicesRepresentationPnn[0][1];
    }
#endif
  }
#endif
  if( PU::isMIP( pu, toChannelType( compID ) ) )
  {
#if MIP_DIMD_LFNST
    intraMode = cu.mipDimdMode;
#else
    intraMode = PLANAR_IDX;
#endif
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (deriveSecondMode)
    {
      secondIntraMode = cu.dimdDerivedIntraDir2nd;
    }
#endif
  }
#if INTRA_TMP
  if( PU::isTmp( pu, toChannelType( compID ) ) )
  {
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      intraMode = cu.intraTmpDimdMode;
#else
      intraMode = PLANAR_IDX;
#endif
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      if (deriveSecondMode)
      {
        secondIntraMode = cu.dimdDerivedIntraDir2nd;
      }
#endif
  }
#endif
#if TIMD
  if (cu.timdFlag && isLuma(compID))
  {
    intraMode = MAP131TO67(intraMode);
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (deriveSecondMode)
    {
      if ((cu.timdInfo.isBlended && !cu.timdMrg) || (cu.timdMrg && cu.timdMrgList[cu.timdMrg - 1].isBlended))
      {
        int timdModeSecondary = cu.timdMrg ? cu.timdMrgList[cu.timdMrg - 1].modes[1] : cu.timdInfo.modes[1];
        secondIntraMode = MAP131TO67(timdModeSecondary);
      }
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      else if (!cu.timdMrg && tu.cs->sps->getImplicitMtsIntraEnabled() && !cu.lfnstIdx)
      {
        CHECK(cu.candModeListForTransform.size() < 2, "Wrong candModeListForTransform size");
        secondIntraMode = cu.candModeListForTransform[1]; //no mapping
      }
#endif
    }
#endif
  }
#endif
#if SGPM
  if ( PU::isSgpm(pu, toChannelType(compID)) )
  {
#if JVET_AK0222_SGPM_DIMD_LFNST
    const bool applyDerivation = cu.lwidth() * cu.lheight() < MAX_SGPM_VIPM_SIZE;
    bool isMode1Valid = applyDerivation;
    bool isMode2Valid = applyDerivation;
    isMode1Valid &= abs(cu.dimdDerivedIntraDir - cu.sgpmList[cu.sgpmIdx].mode0) <= SGPM_VIPM_TH || abs(cu.dimdDerivedIntraDir - cu.sgpmList[cu.sgpmIdx].mode1) <= SGPM_VIPM_TH;
    isMode2Valid &= abs(cu.dimdDerivedIntraDir2nd - cu.sgpmList[cu.sgpmIdx].mode0) <= SGPM_VIPM_TH || abs(cu.dimdDerivedIntraDir2nd - cu.sgpmList[cu.sgpmIdx].mode1) <= SGPM_VIPM_TH;

    if (isMode1Valid)
    {
      intraMode = cu.dimdDerivedIntraDir;
    }
    else if (isMode2Valid)
    {
      intraMode = cu.dimdDerivedIntraDir2nd;
    }
    else
#endif
    {
      intraMode =
#if RSGPM
        PU::isRegressionSgpm(pu) ? cu.sgpmDimdMode :
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[cu.sgpmList[cu.sgpmIdx].splitDir]].angleIdx];
#else
        g_geoAngle2IntraAng[g_geoParams[cu.sgpmList[cu.sgpmIdx].splitDir].angleIdx];
#endif
    }
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (deriveSecondMode)
    {
      secondIntraMode = intraMode != cu.dimdDerivedIntraDir2nd ? cu.dimdDerivedIntraDir2nd : cu.dimdDerivedIntraDir;
    }
#endif
  }
#endif
#if TMRL
  if (cu.tmrlFlag && isLuma(compID))
  {
    intraMode = MAP131TO67( intraMode );
  }
#endif
#if EIP
  if (PU::isEIP(pu, toChannelType(compID)))
  {
    intraMode = cu.eipModel.eipDimdMode;
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (deriveSecondMode)
    {
      secondIntraMode = cu.eipModel.eipDimdMode2nd;
    }
#endif
  }
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  if (CU::isInter(cu))
  {
    intraMode = cu.dimdDerivedIntraDir;
  }
  if (cu.geoFlag)
  {
#if JVET_AI0050_INTER_MTSS
    intraMode = cu.dimdDerivedIntraDir;
#else
    intraMode = g_geoAngle2IntraAng[g_geoParams[pu.geoSplitDir].angleIdx];
#endif
  }
#endif
#if JVET_AI0050_INTER_MTSS
  if (cu.lfnstIntra)
  {
    intraMode = cu.dimdDerivedIntraDir2nd;
  }
#endif

#if DIMD && (JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION)
  if (cu.obicFlag && cu.obicInfo.obicIsBlend)
  {
    if (deriveSecondMode)
    {
      secondIntraMode = cu.obicInfo.obicModes[1];
    }
  }
#endif

  CHECK( intraMode >= NUM_INTRA_MODE, "Invalid intra mode" );

#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (tu.cs->sps->getImplicitMtsIntraEnabled() && !cu.lfnstIdx) // Implicit MTS : ensure the second candidate
  {
    bool secModeFound = secondIntraMode != NOT_VALID && secondIntraMode != intraMode;
    if (!secModeFound
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      && intraMode != PNN_IDX
#endif
#if SGPM
      && !cu.sgpmFlag
#endif
#if TIMD
      && !cu.timdFlag
#endif
#if EIP
      && !cu.eipFlag
#endif
      )
    {
      CHECK(cu.candModeListForTransform.size() < 2, "Wrong candModeListForTransform size");

      for (int i = 0; i < 2; i++)
      {
        int testMode = cu.candModeListForTransform[i];
        if (testMode != intraMode)
        {
          secondIntraMode = testMode;
          secModeFound = true;
          break;
        }
      }
    }
    else if (!secModeFound)
    {
      static const std::vector<int> stuffingModes = { PLANAR_IDX, DC_IDX, HOR_IDX, VER_IDX };
      for (auto mode : stuffingModes)
      {
        if (mode != intraMode)
        {
          secondIntraMode = mode;
          break;
        }
      }
    }
    return std::make_pair(intraMode, secondIntraMode);
  }
#endif

  uint32_t lfnstIntraMode = getLfnstIntraMode(PU::getWideAngle(tu, intraMode, compID));
#if JVET_AK0217_INTRA_MTSS
  if (tu.mdirIdx[compID] == 0)
#endif
  {
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    return std::make_pair(lfnstIntraMode, 0);
#else
    return lfnstIntraMode;
#endif
  }

  // Intra MTSS : ensure and check the second candidate
#if JVET_AK0217_INTRA_MTSS
  bool transposeFlag = getTransposeFlag(lfnstIntraMode);
  const uint8_t* lut =
#if JVET_W0119_LFNST_EXTENSION
    cu.cs->sps->getUseLfnstExt() ? g_extLfnstLut :
#endif
    g_vvcLfnstLut;

  uint32_t secondLfnstIntraMode = NOT_VALID;
  bool validMode = secondIntraMode != NOT_VALID && secondIntraMode < NUM_LUMA_MODE;

  if (validMode)
  {
    secondLfnstIntraMode = getLfnstIntraMode(PU::getWideAngle(tu, secondIntraMode, compID));

    if (lut[secondLfnstIntraMode] == lut[lfnstIntraMode] && getTransposeFlag(secondLfnstIntraMode) == transposeFlag)
    {
      validMode = false;
    }
  }

  if (!validMode)
  {
    CHECK( cu.candModeListForTransformMtss.empty(), "Candidate list is empty" );
    for (int cand : cu.candModeListForTransformMtss)
    {
      secondIntraMode = cand;
      secondLfnstIntraMode = getLfnstIntraMode(PU::getWideAngle(tu, secondIntraMode, compID));
      if (lut[secondLfnstIntraMode] != lut[lfnstIntraMode] || getTransposeFlag(secondLfnstIntraMode) != transposeFlag)
      {
        validMode = true;
        break;
      }
    }
    if(!validMode)
    {
      secondIntraMode = cu.candModeListForTransformMtss[0];
      secondLfnstIntraMode = getLfnstIntraMode(PU::getWideAngle(tu, secondIntraMode, compID));
    }
  }


#if NSPT_GROUPS
  int modeDiff = std::abs((int)secondIntraMode - (int)intraMode);
  const bool allowNspt = CU::isNsptAllowed(cu, area.width, area.height);
  if (allowNspt && modeDiff <= 2)
  {
    secondGroup = true;
  }
#endif
  if (secondGroup)
  {
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    return std::make_pair(lfnstIntraMode, 0);
#else
    return lfnstIntraMode;
#endif
  }
  else
  {
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    return std::make_pair(secondLfnstIntraMode, 0);
#else
    return secondLfnstIntraMode;
#endif
  }
#endif
}

#if JVET_W0119_LFNST_EXTENSION
bool getUseLfnstExtSignaling(const SPS& sps, int width, int height)
{
  bool isExtended = sps.getUseLfnstExt();
#if JVET_AC0130_NSPT
  isExtended |= sps.getUseNspt() && isNsptAllowed(width, height);
#endif
  return isExtended;
}
bool CU::getUseLfnstExtSignaling(const CodingUnit& cu, int chIdx)
{
  int width  = cu.blocks[chIdx].width;
  int height = cu.blocks[chIdx].height;
#if JVET_AI0050_SBT_LFNST && JVET_AC0130_NSPT
  if (CU::isInter(cu) && cu.sbtInfo)
  {
    for (auto& currTU: CU::traverseTUs(cu))
    {
      if (!currTU.noResidual)
      {
        width  = currTU.lwidth();
        height = currTU.lheight();
        break;
      }
    }
  }
#endif
  return getUseLfnstExtSignaling(*cu.cs->sps, width, height);
}
#else
bool getUseLfnstExtSignaling(const SPS& sps, int width, int height) { return false; }
bool CU::getUseLfnstExtSignaling(const CodingUnit& cu, int chIdx) { return false; }
#endif

#if NSPT_GROUPS
int TU::getNsptGroup(const TransformUnit& tu, const ComponentID compID
#if JVET_AK0217_INTRA_MTSS
  , bool secondGroup
#endif
)
{
  const CodingUnit& cu   = *tu.cu;
  // Conventional intra mode
  int nsptGroup = 0;
#if TIMD
  if (cu.timdFlag)
  {
    nsptGroup = 1;
  }
#endif
#if DIMD
  if (cu.dimdFlag)
  {
    nsptGroup = 1;
  }
#endif
  if (cu.mipFlag)
  {
    nsptGroup = 1;
  }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  const CompArea& area = tu.blocks[compID];
  uint32_t intraMode   = PU::getFinalIntraMode(*tu.cs->getPU(area.pos(), toChannelType(compID)), toChannelType(compID));
  if (intraMode == PNN_IDX)
  {
    nsptGroup = 1;
  }
#endif
#if INTRA_TMP
  if (cu.tmpFlag)
  {
    nsptGroup = 2;
  }
#endif
  if (CU::isInter(cu))
  {
    nsptGroup = 2;
  }
#if JVET_AK0217_INTRA_MTSS
  if (secondGroup)
  {
    nsptGroup = nsptGroup > 0 ? 0 : 1;
  }
#endif
  return nsptGroup;
}
#endif

#if JVET_AC0130_NSPT
bool CU::isNsptAllowed(const CodingUnit& cu, int width, int height)
{
  bool allowNspt = isLfnstEnabled(cu);
  allowNspt &= cu.cs->sps->getUseNspt();
  allowNspt &= ::isNsptAllowed(width, height);
  return allowNspt;
}

bool isNsptAllowed( int width, int height )
{
  bool allowNspt = ( ( width == 4 && height == 4 )  || ( width == 8 && height == 8 )  || ( width == 4 && height == 8 )  || ( width == 8 && height == 4 )
                  || ( width == 4 && height == 16 ) || ( width == 16 && height == 4 ) || ( width == 8 && height == 16 ) || ( width == 16 && height == 8 )
#if JVET_AE0086_LARGE_NSPT
                  || ( width == 4 && height == 32 ) || ( width == 32 && height == 4 ) || ( width == 8 && height == 32 ) || ( width == 32 && height == 8 )
#endif
                   );

  return allowNspt;
}
#endif


// other tools

uint32_t getCtuAddr( const Position& pos, const PreCalcValues& pcv )
{
  return ( pos.x >> pcv.maxCUWidthLog2 ) + ( pos.y >> pcv.maxCUHeightLog2 ) * pcv.widthInCtus;
}

bool allowLfnstWithMip(const Size& block)
{
#if MIP_DIMD_LFNST
  if (block.width >= 4 && block.height >= 4)
#else
  if (block.width >= 16 && block.height >= 16)
#endif
  {
    return true;
  }
  return false;
}

#if INTRA_TMP
bool allowLfnstWithTmp()
{
  return true;
}
#endif

#if DIMD
bool CU::isObicAvail(const CodingUnit &cu)
{
  if (!cu.lumaPos().x && !cu.lumaPos().y)
  {
    return false;
  }
  if (!cu.Y().valid() /*|| cu.predMode != MODE_INTRA*/ || !isLuma(cu.chType) || !cu.slice->getSPS()->getUseDimd() || !cu.slice->getSPS()->getUseObic() || cu.Y().area() <= 32)
  {
    return false;
  }
  if (!CU::checkAvailBlocks(cu))
  {
    return false;
  }
  return true;
}
#endif

#if DIMD || TIMD
static inline const CodingUnit* getNeighbour(const CodingUnit &cu, size_t idx)
{
  static_assert(g_nonAdjacentOffsetXTable.size() == g_nonAdjacentOffsetYTable.size());
  CHECK(!(idx < MAX_NONADJACENT_CU), "Invalid non-adjacent neighbour index");
  const int widthLog2MinusMinCU = floorLog2(cu.lwidth()) - MIN_CU_LOG2;
  const int heightLog2MinusMinCU = floorLog2(cu.lheight()) - MIN_CU_LOG2;
  const int dx = g_nonAdjacentOffsetXTable[widthLog2MinusMinCU][idx];
  const int dy = g_nonAdjacentOffsetYTable[heightLog2MinusMinCU][idx];
  return cu.cs->getCURestricted(cu.lumaPos().offset(dx, dy), cu, ChannelType::LUMA);
}

std::array<const CodingUnit *, MAX_NONADJACENT_CU> CU::nonAdjacentNeighbours(const CodingUnit &cu)
{
  std::array<const CodingUnit *, MAX_NONADJACENT_CU> neighbours;
  for (size_t i = 0; i < neighbours.size(); i++)
  {
    neighbours[i] = getNeighbour(cu, i);
  }
  return neighbours;
}

bool CU::checkAvailBlocks(const CodingUnit &cu)
{
  const int step = 4;
  const CodingUnit *cuLeft = NULL;
  const CodingUnit *cuTop = NULL;
  for (int i = 0; i <= cu.lheight() && cu.lx(); i += step)
  {
    cuLeft = cu.cs->getCURestricted(cu.lumaPos().offset(-1, i), cu, ChannelType::LUMA);
    if (CU::isObicEligible(cuLeft))
    {
      return true;
    }
  }

  for (int i = 0; i <= cu.lwidth() && cu.ly(); i += step)
  {
    cuTop = cu.cs->getCURestricted(cu.lumaPos().offset(i, -1), cu, ChannelType::LUMA);
    if (CU::isObicEligible(cuTop))
    {
      return true;
    }
  }

  const CodingUnit* cuNeighbour = cu.cs->getCURestricted(cu.lumaPos().offset(-1, -1), cu, ChannelType::LUMA);
  if (CU::isObicEligible(cuNeighbour))
  {
    return true;
  }

  const CodingUnit *cuLeft2 = cuLeft ? cu.cs->getCURestricted(cuLeft->lumaPos().offset(cuLeft->lwidth() - 1, cuLeft->lheight()), cu, ChannelType::LUMA) : NULL;
  const CodingUnit *cuTop2 = cuTop ? cu.cs->getCURestricted(cuTop->lumaPos().offset(cuTop->lwidth(), cuTop->lheight() - 1), cu, ChannelType::LUMA) : NULL;
  cuNeighbour = cuLeft2;
  if (CU::isObicEligible(cuNeighbour))
  {
    return true;
  }
  
  cuNeighbour = cuTop2;
  if (CU::isObicEligible(cuNeighbour))
  {
    return true;
  }
      
  cuNeighbour = cuLeft2 ? cu.cs->getCURestricted(cuLeft2->lumaPos().offset(cuLeft2->lwidth() - 1, cuLeft2->lheight()), cu, ChannelType::LUMA) : NULL;
  if (CU::isObicEligible(cuNeighbour))
  {
    return true;
  }
  
  cuNeighbour = cuTop2 ? cu.cs->getCURestricted(cuTop2->lumaPos().offset(cuTop2->lwidth(), cuTop2->lheight() - 1), cu, ChannelType::LUMA) : NULL;
  if (CU::isObicEligible(cuNeighbour))
  {
    return true;
  }

  for (const CodingUnit *nonAdjacentNeighbour : CU::nonAdjacentNeighbours(cu))
  {
    if (CU::isObicEligible(nonAdjacentNeighbour))
    {
      return true;
    }
  }

  return false;
}
bool CU::isObicEligible(const CodingUnit *cu)
{
  if (cu
      && CU::isIntra(*cu)
      && !cu->mipFlag
      && !CU::isIBC(*cu)
      && !CU::isPLT(*cu)
#if INTRA_TMP
      && !(cu->tmpFlag && cu->slice->getSliceType() != I_SLICE)
#endif
#if EIP
      && !(cu->eipFlag && cu->slice->getSliceType() != I_SLICE)
#endif
      )
  {
    return true;
  }
  return false;
}
void CU::checkObicEligiblity(const CodingUnit *cu, static_vector<const CodingUnit*, MAX_CU_MAP> &cuNeighbours)
{
  if (cu
      && CU::isIntra(*cu)
      && !cu->mipFlag
      && !CU::isIBC(*cu)
      && !CU::isPLT(*cu)
#if INTRA_TMP
      && !(cu->tmpFlag && cu->slice->getSliceType() != I_SLICE)
#endif
#if EIP
      && !(cu->eipFlag && cu->slice->getSliceType() != I_SLICE)
#endif
      )
  {
    bool added = false;
    for (int i = 0; i < cuNeighbours.size(); i++)
    {
      if (cu->lx() == cuNeighbours[i]->lx() && cu->ly() == cuNeighbours[i]->ly())
      {
        added = true;
        break;
      }
    }
    if (!added && cuNeighbours.size() < MAX_CU_MAP)
    {
      cuNeighbours.push_back(cu);
    }
  }
}
#endif

#if GREEN_METADATA_SEI_ENABLED
void writeGMFAOutput(FeatureCounterStruct& featureCounterUpdated, FeatureCounterStruct& featureCounterOld, std::string GMFAFile,bool lastFrame )
{
  std::string fileName = std::string("");
  std::string matlabFile = std::string("");
  if (GMFAFile.length() == 0)
  {
    return;
  }
  fileName = GMFAFile;
  size_t strStart = 0;
  size_t strEnd = 0;
  
  int64_t codedFrames = featureCounterUpdated.iSlices + featureCounterUpdated.bSlices + featureCounterUpdated.pSlices;
  strEnd = fileName.rfind('.');
  strEnd = strEnd == fileName.length() ? 0 : strEnd;

  if (!lastFrame)
  {
    fileName = fileName.substr(0, strEnd) + "_" + std::to_string(codedFrames) + fileName.substr(strEnd, fileName.length());
  }
  
  strStart = fileName.find_last_of("/\\");
  strStart = strStart == fileName.length() ? 0 : strStart+1;

  matlabFile = fileName.substr(strStart, strEnd-strStart);
  std::ofstream featureFile(fileName);

  featureFile << "function [n]=";
  featureFile << matlabFile.c_str();
  featureFile << "() \n";
  //General features
  featureFile << "\tn.EO = 1;\n";
  featureFile << "\tn.ISlice = " << featureCounterUpdated.iSlices-featureCounterOld.iSlices << ";\n";
  featureFile << "\tn.PSlice = " << featureCounterUpdated.pSlices-featureCounterOld.pSlices << ";\n";
  featureFile << "\tn.BSlice = " << featureCounterUpdated.bSlices-featureCounterOld.bSlices << ";\n";
  
  featureFile << "\tn.width  = " << featureCounterUpdated.width << " ; \n";
  featureFile << "\tn.height = " << featureCounterUpdated.height << " ; \n";
  featureFile << "\tn.baseQP = [...\n\t";
  for (int iter = 0; iter < 64; iter++)
  {
    featureFile << " " << featureCounterUpdated.baseQP[iter]-featureCounterOld.baseQP[iter] << " ";
    if (iter % 8 == 7 && iter != 63)
    {
      featureFile << " ...\n\t";
    }
  }
  featureFile << "]; \n ";
  
  featureFile << "\tn.bytes  = " << featureCounterUpdated.bytes << " ; \n";
  featureFile << "\tn.is8bit = " << featureCounterUpdated.is8bit << " ; \n";
  featureFile << "\tn.is10bit = " << featureCounterUpdated.is10bit << " ; \n";
  featureFile << "\tn.is12bit = " << featureCounterUpdated.is12bit << " ; \n";
  featureFile << "\tn.isYUV400 = " << featureCounterUpdated.isYUV400 << " ; \n";
  featureFile << "\tn.isYUV420 = " << featureCounterUpdated.isYUV420 << " ; \n";
  featureFile << "\tn.isYUV422 = " << featureCounterUpdated.isYUV422 << " ; \n";
  featureFile << "\tn.isYUV444 = " << featureCounterUpdated.isYUV444 << " ; \n";
  //Intra Feature
  featureToFile(featureFile, featureCounterUpdated.intraBlockSizes, "intraBlocks",true,featureCounterOld.intraBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaPlaBlockSizes, "intraPlaLuma",true,featureCounterOld.intraLumaPlaBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaDcBlockSizes, "intraDCLuma",true,featureCounterOld.intraLumaDcBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaHvdBlockSizes, "intraHVDLuma",true,featureCounterOld.intraLumaHvdBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaHvBlockSizes, "intraHVLuma",true,featureCounterOld.intraLumaHvBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaAngBlockSizes, "intraAngLuma",true,featureCounterOld.intraLumaAngBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaPlaBlockSizes, "intraPlaChroma",true,featureCounterOld.intraChromaPlaBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaDcBlockSizes, "intraDCChroma",true,featureCounterOld.intraChromaDcBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaHvdBlockSizes, "intraHVDChroma",true,featureCounterOld.intraChromaHvdBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaHvBlockSizes, "intraHVChroma",true,featureCounterOld.intraChromaHvBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaAngBlockSizes, "intraAngChroma",true,featureCounterOld.intraChromaAngBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaCrossCompBlockSizes, "intraCrossComp",true,featureCounterOld.intraChromaCrossCompBlockSizes);
  
  featureToFile(featureFile, featureCounterUpdated.intraPDPCBlockSizes, "intraPDPC",true,featureCounterOld.intraPDPCBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaPDPCBlockSizes, "intraLumaPDPC",true,featureCounterOld.intraLumaPDPCBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaPDPCBlockSizes, "intraChromaPDPC",true,featureCounterOld.intraChromaPDPCBlockSizes);
  
  featureToFile(featureFile, featureCounterUpdated.intraMIPBlockSizes, "intraMIP",true,featureCounterOld.intraMIPBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraLumaMIPBlockSizes, "intraLumaMIP",true,featureCounterOld.intraLumaMIPBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.intraChromaMIPBlockSizes, "intraChromaMIP",true,featureCounterOld.intraChromaMIPBlockSizes);
  
  featureToFile(featureFile, featureCounterUpdated.IBCBlockSizes, "intraIBC",true,featureCounterOld.IBCBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.IBCLumaBlockSizes, "intraLumaIBC",true,featureCounterOld.IBCLumaBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.IBCChromaBlockSizes, "intraChromaIBC",true,featureCounterOld.IBCChromaBlockSizes);
  
  featureToFile(featureFile, featureCounterUpdated.intraSubPartitionsHorizontal, "intraSubPartitionsHorizontal",true,featureCounterOld.intraSubPartitionsHorizontal);
  featureToFile(featureFile, featureCounterUpdated.intraLumaSubPartitionsHorizontal, "intraLumaSubPartitionsHorizontal",true,featureCounterOld.intraLumaSubPartitionsHorizontal);
  featureToFile(featureFile, featureCounterUpdated.intraChromaSubPartitionsHorizontal,"intraChromaSubPartitionsHorizontal",true,featureCounterOld.intraChromaSubPartitionsHorizontal);
  
  featureToFile(featureFile, featureCounterUpdated.intraSubPartitionsVertical, "intraSubPartitionsVertical",true,featureCounterOld.intraSubPartitionsVertical);
  featureToFile(featureFile, featureCounterUpdated.intraLumaSubPartitionsVertical, "intraLumaSubPartitionsVertical",true,featureCounterOld.intraLumaSubPartitionsVertical);
  featureToFile(featureFile, featureCounterUpdated.intraChromaSubPartitionsVertical, "intraChromaSubPartitionsVertical",true,featureCounterOld.intraChromaSubPartitionsVertical);
  
  //Inter
  featureToFile(featureFile, featureCounterUpdated.interBlockSizes, "interBlocks",true,featureCounterOld.interBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.interLumaBlockSizes, "interLumaBlocks",true,featureCounterOld.interLumaBlockSizes);
  featureToFile(featureFile, featureCounterUpdated.interChromaBlockSizes, "interChromaBlocks",true,featureCounterOld.interChromaBlockSizes);
  
  featureToFile(featureFile, featureCounterUpdated.interInterBlocks, "interInter",true,featureCounterOld.interInterBlocks);
  featureToFile(featureFile, featureCounterUpdated.interLumaInterBlocks, "interLumaInter",true,featureCounterOld.interLumaInterBlocks);
  featureToFile(featureFile, featureCounterUpdated.interChromaInterBlocks, "interChromaInter",true,featureCounterOld.interChromaInterBlocks);
  
  featureToFile(featureFile, featureCounterUpdated.interMergeBlocks, "interMerge",true,featureCounterOld.interMergeBlocks);
  featureToFile(featureFile, featureCounterUpdated.interLumaMergeBlocks, "interLumaMerge",true,featureCounterOld.interLumaMergeBlocks);
  featureToFile(featureFile, featureCounterUpdated.interChromaMergeBlocks, "interChromaMerge",true,featureCounterOld.interChromaMergeBlocks);
  
  featureToFile(featureFile, featureCounterUpdated.interSkipBlocks, "interSkip",true,featureCounterOld.interSkipBlocks);
  featureToFile(featureFile, featureCounterUpdated.interLumaSkipBlocks, "interLumaSkip",true,featureCounterOld.interLumaSkipBlocks);
  featureToFile(featureFile, featureCounterUpdated.interChromaSkipBlocks, "interChromaSkip",true,featureCounterOld.interChromaSkipBlocks);
  
  featureToFile(featureFile, featureCounterUpdated.affine, "interAffine",true,featureCounterOld.affine);
  featureToFile(featureFile, featureCounterUpdated.affineLuma, "interLumaAffine",true,featureCounterOld.affineLuma);
  featureToFile(featureFile, featureCounterUpdated.affineChroma, "interChromaAffine",true,featureCounterOld.affineChroma);
  
  featureToFile(featureFile, featureCounterUpdated.affineInter, "interAffineInter",true,featureCounterOld.affineInter);
  featureToFile(featureFile, featureCounterUpdated.affineLumaInter, "interLumaAffineInter",true,featureCounterOld.affineLumaInter);
  featureToFile(featureFile, featureCounterUpdated.affineChromaInter, "interChromaAffineInter",true,featureCounterOld.affineChromaInter);
  
  featureToFile(featureFile, featureCounterUpdated.affineMerge, "interAffineMerge",true,featureCounterOld.affineMerge);
  featureToFile(featureFile, featureCounterUpdated.affineLumaMerge, "interLumaAffineMerge",true,featureCounterOld.affineLumaMerge);
  featureToFile(featureFile, featureCounterUpdated.affineChromaMerge, "interChromaAffineMerge",true,featureCounterOld.affineChromaMerge);
  
  featureToFile(featureFile, featureCounterUpdated.affineSkip, "interAffineSkip",true,featureCounterOld.affineSkip);
  featureToFile(featureFile, featureCounterUpdated.affineLumaSkip, "interLumaAffineSkip",true,featureCounterOld.affineLumaSkip);
  featureToFile(featureFile, featureCounterUpdated.affineChromaSkip, "interChromaAffineSkip",true,featureCounterOld.affineChromaSkip);
  
  featureToFile(featureFile, featureCounterUpdated.geo, "geo",true,featureCounterOld.geo);
  featureToFile(featureFile, featureCounterUpdated.geoLuma, "geoLuma",true,featureCounterOld.geoLuma);
  featureToFile(featureFile, featureCounterUpdated.geoChroma, "geoChroma",true,featureCounterOld.geoChroma);
  
  featureToFile(featureFile, featureCounterUpdated.dmvrBlocks, "dmvrBlocks",true,featureCounterOld.dmvrBlocks);
  featureToFile(featureFile, featureCounterUpdated.bdofBlocks, "bdofBlocks",true,featureCounterOld.bdofBlocks);

  featureFile << "\tn.uniPredPel  = " << featureCounterUpdated.uniPredPel-featureCounterOld.uniPredPel << " ; \n";
  featureFile << "\tn.biPredPel   = " << featureCounterUpdated.biPredPel-featureCounterOld.biPredPel << " ; \n";
  featureFile << "\tn.fracPelHor  = " << featureCounterUpdated.fracPelHor-featureCounterOld.fracPelHor << " ; \n";
  featureFile << "\tn.fracPelVer  = " << featureCounterUpdated.fracPelVer-featureCounterOld.fracPelVer << " ; \n";
  featureFile << "\tn.fracPelBoth = " << featureCounterUpdated.fracPelBoth-featureCounterOld.fracPelBoth << " ; \n";
  featureFile << "\tn.copyCUPel   = " << featureCounterUpdated.copyCUPel-featureCounterOld.copyCUPel << " ; \n";
  
  featureFile << "\tn.affineFracPelHor  = " << featureCounterUpdated.affineFracPelHor-featureCounterOld.affineFracPelHor << " ; \n";
  featureFile << "\tn.affineFracPelVer  = " << featureCounterUpdated.affineFracPelVer-featureCounterOld.affineFracPelVer << " ; \n";
  featureFile << "\tn.affineFracPelBoth = " << featureCounterUpdated.affineFracPelBoth-featureCounterOld.affineFracPelBoth << " ; \n";
  featureFile << "\tn.affineCopyCUPel   = " << featureCounterUpdated.affineCopyCUPel-featureCounterOld.affineCopyCUPel << " ; \n";
  
  //Transform
  featureToFile(featureFile, featureCounterUpdated.transformBlocks, "transform",true,featureCounterOld.transformBlocks);
  featureToFile(featureFile, featureCounterUpdated.transformLumaBlocks, "transformLuma",true,featureCounterOld.transformLumaBlocks);
  featureToFile(featureFile, featureCounterUpdated.transformChromaBlocks, "transformChroma",true,featureCounterOld.transformChromaBlocks);
  
  featureToFile(featureFile, featureCounterUpdated.transformSkipBlocks, "transformSkip",true,featureCounterOld.transformSkipBlocks);
  featureToFile(featureFile, featureCounterUpdated.transformLumaSkipBlocks, "transformLumaSkip",true,featureCounterOld.transformLumaSkipBlocks);
  featureToFile(featureFile, featureCounterUpdated.transformChromaSkipBlocks, "transformChromaSkip",true,featureCounterOld.transformChromaSkipBlocks);
  
  featureFile << "\tn.transformLfnst4  = " << featureCounterUpdated.transformLfnst4-featureCounterOld.transformLfnst4 << " ; \n";
  featureFile << "\tn.transformLfnst8  = " << featureCounterUpdated.transformLfnst8-featureCounterOld.transformLfnst8 << " ; \n";
  
  featureFile << "\tn.nrOfCoeff  = " << featureCounterUpdated.nrOfCoeff-featureCounterOld.nrOfCoeff << " ; \n";
  featureFile << "\tn.coeffG1    = " << featureCounterUpdated.coeffG1-featureCounterOld.coeffG1 << " ; \n";
  featureFile << "\tn.valueOfCoeff  = " << featureCounterUpdated.valueOfCoeff-featureCounterOld.valueOfCoeff << " ; \n";
  //In-Loop
  featureFile << "\tn.BS0  = " << featureCounterUpdated.boundaryStrength[0]-featureCounterOld.boundaryStrength[0] << " ; \n";
  featureFile << "\tn.BS1  = " << featureCounterUpdated.boundaryStrength[1]-featureCounterOld.boundaryStrength[1] << " ; \n";
  featureFile << "\tn.BS2  = " << featureCounterUpdated.boundaryStrength[2]-featureCounterOld.boundaryStrength[2] << " ; \n";
  featureFile << "\tn.BSPel0  = " << featureCounterUpdated.boundaryStrengthPel[0]-featureCounterOld.boundaryStrengthPel[0] << " ; \n";
  featureFile << "\tn.BSPel1  = " << featureCounterUpdated.boundaryStrengthPel[1]-featureCounterOld.boundaryStrengthPel[1] << " ; \n";
  featureFile << "\tn.BSPel2  = " << featureCounterUpdated.boundaryStrengthPel[2]-featureCounterOld.boundaryStrengthPel[2] << " ; \n";
  featureFile << "\tn.saoLumaBO  = " << featureCounterUpdated.saoLumaBO-featureCounterOld.saoLumaBO << " ; \n";
  featureFile << "\tn.saoLumaEO  = " << featureCounterUpdated.saoLumaEO-featureCounterOld.saoLumaEO << " ; \n";
  featureFile << "\tn.saoChromaBO  = " << featureCounterUpdated.saoChromaBO-featureCounterOld.saoChromaBO << " ; \n";
  featureFile << "\tn.saoChromaEO  = " << featureCounterUpdated.saoChromaEO-featureCounterOld.saoChromaEO << " ; \n";
  featureFile <<   "\tn.saoLumaPels  = " << featureCounterUpdated.saoLumaPels << " ; \n";
  featureFile <<   "\tn.saoChromaPels  = " << featureCounterUpdated.saoChromaPels << " ; \n";
  featureFile << "\tn.alfLumaType7  = " << featureCounterUpdated.alfLumaType7-featureCounterOld.alfLumaType7 << " ; \n";
  featureFile << "\tn.alfChromaType5 = " << featureCounterUpdated.alfChromaType5-featureCounterOld.alfChromaType5 << " ; \n";
  featureFile <<   "\tn.alfLumaPels  = " << featureCounterUpdated.alfLumaPels << " ; \n";
  featureFile <<   "\tn.alfChromaPels  = " << featureCounterUpdated.alfChromaPels << " ; \n";
  featureFile << "\tn.ccalf = " << featureCounterUpdated.ccalf-featureCounterOld.ccalf  << " ; \n";
  featureFile << "end\n";
  featureFile.close();
}

void featureToFile(std::ofstream& featureFile,int featureCounterReference[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1], std::string featureName,bool calcDifference,int featureCounter[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1])
{
  featureFile <<   "\tn." << featureName << " = [...\n\t";
  for (size_t i = 0; i < MAX_CU_DEPTH+1; i++)
  {
    for (size_t j = 0; j < MAX_CU_DEPTH+1; j++)
    {
      if (calcDifference)
      {
        featureFile << " " << featureCounterReference[j][i]  - featureCounter[j][i] << " ";
      }
      else
      {
        featureFile << " " << featureCounterReference[j][i]  << " ";
      }
    }
    if (i != MAX_CU_DEPTH)
    {
      featureFile << ";... \n\t";
    }
  }
  featureFile << "]; \n ";
}

void countFeatures(FeatureCounterStruct& featureCounter, CodingStructure& cs, const UnitArea& ctuArea)
{
  SizeType             cuWidthIdx     = MAX_UINT;
  SizeType             cuHeightIdx    = MAX_UINT;

  for (auto &currCU: cs.traverseCUs(ctuArea, ChannelType::LUMA))
  {
    cuWidthIdx  = floorLog2(currCU.lwidth());
    cuHeightIdx = floorLog2(currCU.lheight());
    if ((cuWidthIdx <= MAX_CU_DEPTH+1) && (cuHeightIdx <= MAX_CU_DEPTH+1))
    {
      if (currCU.predMode == MODE_INTRA)   // Intra-Mode
      {
        for (auto &currPU: CU::traversePUs(currCU))
        {
          SizeType puWidthIdx  = floorLog2(currPU.Y().width);
          SizeType puHeightIdx = floorLog2(currPU.Y().height);
          if ((puWidthIdx <= MAX_CU_DEPTH+1) && (puHeightIdx <= MAX_CU_DEPTH+1))
          {
            featureCounter.intraBlockSizes[puWidthIdx][puHeightIdx]++;
            SizeType lumaPredDir = currPU.intraDir[ChannelType::LUMA];
            if (currCU.mipFlag)
            {
              featureCounter.intraMIPBlockSizes[puWidthIdx][puHeightIdx]++;
              featureCounter.intraLumaMIPBlockSizes[puWidthIdx][puHeightIdx]++;
            }
            else
            {
              if (lumaPredDir == PLANAR_IDX)
              {
                featureCounter.intraLumaPlaBlockSizes[puWidthIdx][puHeightIdx]++;
              }
              else if (lumaPredDir == DC_IDX)
              {
                featureCounter.intraLumaDcBlockSizes[puWidthIdx][puHeightIdx]++;
              }
              else if (lumaPredDir == HOR_IDX || lumaPredDir == VER_IDX || lumaPredDir == DIA_IDX)
              {
                featureCounter.intraLumaHvdBlockSizes[puWidthIdx][puHeightIdx]++;
              }
              else
              {
                featureCounter.intraLumaAngBlockSizes[puWidthIdx][puHeightIdx]++;
              }
            }
            bool tempPDPC =
              (currPU.Y().width >= MIN_TB_SIZEY && currPU.Y().height >= MIN_TB_SIZEY) && isLuma(COMPONENT_Y)
                ? currPU.multiRefIdx
                : false;
            if (tempPDPC)
            {
              featureCounter.intraPDPCBlockSizes[puWidthIdx][puHeightIdx]++;
              featureCounter.intraLumaPDPCBlockSizes[puWidthIdx][puHeightIdx]++;
            }
          }
        }
      }
      else if (currCU.predMode == MODE_IBC)   // IBC-Mode
      {
        featureCounter.IBCBlockSizes[cuWidthIdx][cuHeightIdx]++;
        featureCounter.IBCLumaBlockSizes[cuWidthIdx][cuHeightIdx]++;
      }
      else if (currCU.predMode == MODE_INTER)   // Inter-Mode
      {
        featureCounter.interBlockSizes[cuWidthIdx][cuHeightIdx]++;
        featureCounter.interLumaBlockSizes[cuWidthIdx][cuHeightIdx]++;
        featureCounter.interBlockSizes[cuWidthIdx-1][cuHeightIdx-1] += 2;
        featureCounter.interChromaBlockSizes[cuWidthIdx-1][cuHeightIdx-1] += 2;
        if (currCU.skip)
        {
          featureCounter.interSkipBlocks[cuWidthIdx][cuHeightIdx]++;
          featureCounter.interLumaSkipBlocks[cuWidthIdx][cuHeightIdx]++;
          featureCounter.interSkipBlocks[cuWidthIdx-1][cuHeightIdx-1] += 2;
          featureCounter.interChromaSkipBlocks[cuWidthIdx-1][cuHeightIdx-1] += 2;
          if (currCU.affine)
          {
            featureCounter.affine[cuWidthIdx][cuHeightIdx]++;
            featureCounter.affineLuma[cuWidthIdx][cuHeightIdx]++;
            featureCounter.affineSkip[cuWidthIdx][cuHeightIdx]++;
            featureCounter.affineLumaSkip[cuWidthIdx][cuHeightIdx]++;
            featureCounter.affine[cuWidthIdx-1][cuHeightIdx-1] += 2;
            featureCounter.affineChroma[cuWidthIdx-1][cuHeightIdx-1] += 2;
            featureCounter.affineSkip[cuWidthIdx-1][cuHeightIdx-1] += 2;
            featureCounter.affineChromaSkip[cuWidthIdx-1][cuHeightIdx-1] += 2;
          }
        }
        else
        {
          for (auto &currPU: CU::traversePUs(currCU))
          {
            SizeType puWidthIdx  = floorLog2(currPU.lwidth());
            SizeType puHeightIdx = floorLog2(currPU.lheight());
            if ((puWidthIdx <= MAX_CU_DEPTH+1) && (puHeightIdx <= MAX_CU_DEPTH+1))
            {
              if (currPU.mergeFlag)
              {
                featureCounter.interMergeBlocks[puWidthIdx][puHeightIdx]++;
                featureCounter.interLumaMergeBlocks[puWidthIdx][puHeightIdx]++;
                featureCounter.interMergeBlocks[puWidthIdx-1][puHeightIdx-1] += 2;
                featureCounter.interChromaMergeBlocks[puWidthIdx-1][puHeightIdx-1] += 2;
                if (currCU.affine)
                {
                  featureCounter.affine[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineLuma[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineMerge[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineLumaMerge[puWidthIdx][puHeightIdx]++;
                  featureCounter.affine[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineChroma[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineMerge[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineChromaMerge[puWidthIdx-1][puHeightIdx-1] += 2;
                }
              }
              else   // InterInter
              {
                featureCounter.interInterBlocks[puWidthIdx][puHeightIdx]++;
                featureCounter.interLumaInterBlocks[puWidthIdx][puHeightIdx]++;
                featureCounter.interInterBlocks[puWidthIdx-1][puHeightIdx-1] += 2;
                featureCounter.interChromaInterBlocks[puWidthIdx-1][puHeightIdx-1] += 2;
                if (currCU.affine)
                {
                  featureCounter.affine[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineLuma[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineInter[puWidthIdx][puHeightIdx]++;
                  featureCounter.affineLumaInter[puWidthIdx][puHeightIdx]++;
                  featureCounter.affine[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineChroma[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineInter[puWidthIdx-1][puHeightIdx-1] += 2;
                  featureCounter.affineChromaInter[puWidthIdx-1][puHeightIdx-1] += 2;
                }
              }
              if (currPU.cu->geoFlag)
              {
                featureCounter.geo[puWidthIdx][puHeightIdx]++;
                featureCounter.geoLuma[puWidthIdx][puHeightIdx]++;
                featureCounter.geo[puWidthIdx-1][puHeightIdx-1] += 2;
                featureCounter.geoChroma[puWidthIdx-1][puHeightIdx-1] += 2;
              }
            }
          }
        }



        for (auto &currPU: CU::traversePUs(currCU))   // Check whether BDOF or DMVR are used in the current PU
        {
          bool m_DMVRapplied = false;
          bool m_BDOFapplied = false;

          PredictionUnit &pu          = currPU;
          SizeType        puWidthIdx  = floorLog2(currPU.lwidth());
          SizeType        puHeightIdx = floorLog2(currPU.lheight());
          if ((puWidthIdx <= MAX_CU_DEPTH + 1) && (puHeightIdx <= MAX_CU_DEPTH + 1))
          {
            const PPS   &pps        = *pu.cs->pps;
            const Slice &localSlice = *pu.cs->slice;
            CHECK(!pu.cu->affine && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0 && (pu.lwidth() + pu.lheight() == 12),
                  "invalid 4x8/8x4 bi-predicted blocks");

            int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
            int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

            const WPScalingParam *wp0 = pu.cs->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
            const WPScalingParam *wp1 = pu.cs->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);

            bool bioApplied = false;
            if (pu.cs->sps->getBDOFEnabledFlag() && (!pu.cs->picHeader->getBdofDisabledFlag()))
            {
              if (pu.cu->affine)
              {
                bioApplied = false;
              }
              else
              {
                const bool biocheck0 = !((WPScalingParam::isWeighted(wp0) || WPScalingParam::isWeighted(wp1))
                                         && localSlice.getSliceType() == B_SLICE);
                const bool biocheck1 = !(pps.getUseWP() && localSlice.getSliceType() == P_SLICE);
#if MULTI_PASS_DMVR_EXTENSION
                if (biocheck0 && biocheck1 && PU::isSimpleSymmetricBiPred(pu))
#else
                if (biocheck0 && biocheck1 && PU::isSimpleSymmetricBiPred(pu) && (pu.Y().height >= 8)
                    && (pu.Y().width >= 8) && ((pu.Y().height * pu.Y().width) >= 128))
#endif
                {
                  bioApplied = true;
                }
              }

              if (bioApplied && pu.ciipFlag)
              {
                bioApplied = false;
              }

              if (bioApplied && pu.cu->smvdMode)
              {
                bioApplied = false;
              }

              if (pu.cu->cs->sps->getUseBcw() && bioApplied && pu.cu->bcwIdx != BCW_DEFAULT)
              {
                bioApplied = false;
              }
            }
            if (pu.mmvdEncOptMode == 2 && pu.mmvdMergeFlag)
            {
              bioApplied = false;
            }
            bool dmvrApplied = false;
            dmvrApplied      = PU::checkDMVRCondition(pu);

            bool refIsScaled =
              (refIdx0 < 0 ? false
                           : pu.cu->slice->getRefPic(REF_PIC_LIST_0, refIdx0)->isRefScaled(pu.cs->sps, pu.cs->pps))
              || (refIdx1 < 0 ? false : pu.cu->slice->getRefPic(REF_PIC_LIST_1, refIdx1)->isRefScaled(pu.cs->sps, pu.cs->pps));
            dmvrApplied = dmvrApplied && !refIsScaled;
            bioApplied  = bioApplied && !refIsScaled;

            for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
            {
              if (pu.refIdx[refList] < 0)
              {
                continue;
              }

              RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

              CHECK(CU::isIBC(*pu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
              CHECK(CU::isIBC(*pu.cu) && pu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
              CHECK((CU::isInter(*pu.cu) && pu.refIdx[refList] >= localSlice.getNumRefIdx(eRefPicList)),
                    "Invalid reference index");
            }

            m_BDOFapplied = bioApplied;

            if (!pu.cu->geoFlag && (!dmvrApplied) && (!bioApplied) && pps.getWPBiPred()
                && localSlice.getSliceType() == B_SLICE && pu.cu->bcwIdx == BCW_DEFAULT)
            {
              m_DMVRapplied = false;
            }
            else if (!pu.cu->geoFlag && pps.getUseWP() && localSlice.getSliceType() == P_SLICE)
            {
              m_DMVRapplied = false;
            }
            else
            {
              m_DMVRapplied = dmvrApplied;
            }

            if (m_DMVRapplied)
            {
              featureCounter.dmvrBlocks[puWidthIdx][puHeightIdx]++;
            }

            if (m_BDOFapplied)
            {
              featureCounter.bdofBlocks[puWidthIdx][puHeightIdx]++;
            }
          }
        }
      }

      if (currCU.predMode == MODE_INTER)
      {
        const int nShift  = MV_FRACTIONAL_BITS_DIFF;
        const int nOffset = 1 << (nShift - 1);

        for (auto &currPU: CU::traversePUs(currCU))
        {
          int numberOfPels = currPU.lwidth() * currPU.lheight();
          if (!currPU.cu->affine && !currPU.cu->geoFlag)
          {
            if (currPU.interDir != MODE_TYPE_INTRA /* PRED_L1 */)
            {
              Mv mv   = currPU.mv[REF_PIC_LIST_0];
              Mv mvd  = currPU.mvd[REF_PIC_LIST_0];
              mv.hor  = mv.hor >= 0 ? (mv.hor + nOffset) >> nShift : -((-mv.hor + nOffset) >> nShift);
              mv.ver  = mv.ver >= 0 ? (mv.ver + nOffset) >> nShift : -((-mv.ver + nOffset) >> nShift);
              mvd.hor = mvd.hor >= 0 ? (mvd.hor + nOffset) >> nShift : -((-mvd.hor + nOffset) >> nShift);
              mvd.ver = mvd.ver >= 0 ? (mvd.ver + nOffset) >> nShift : -((-mvd.ver + nOffset) >> nShift);

              if (currPU.interDir == 3)
              {
                featureCounter.biPredPel += numberOfPels;
              }
              else
              {
                featureCounter.uniPredPel += numberOfPels;
              }

              if (mv.hor == 0 && mv.ver == 0)
              {
                featureCounter.copyCUPel += numberOfPels;
              }
              if (mv.hor != 0 && mv.ver == 0)
              {
                featureCounter.fracPelHor += numberOfPels;
              }
              if (mv.hor == 0 && mv.ver != 0)
              {
                featureCounter.fracPelVer += numberOfPels;
              }
              if (mv.hor != 0 && mv.ver != 0)
              {
                featureCounter.fracPelBoth += numberOfPels;
              }
            }
            if (currPU.interDir != 1 /* PRED_L1 */)
            {
              Mv mv   = currPU.mv[REF_PIC_LIST_1];
              Mv mvd  = currPU.mvd[REF_PIC_LIST_1];
              mv.hor  = mv.hor >= 0 ? (mv.hor + nOffset) >> nShift : -((-mv.hor + nOffset) >> nShift);
              mv.ver  = mv.ver >= 0 ? (mv.ver + nOffset) >> nShift : -((-mv.ver + nOffset) >> nShift);
              mvd.hor = mvd.hor >= 0 ? (mvd.hor + nOffset) >> nShift : -((-mvd.hor + nOffset) >> nShift);
              mvd.ver = mvd.ver >= 0 ? (mvd.ver + nOffset) >> nShift : -((-mvd.ver + nOffset) >> nShift);

              if (currPU.interDir != 3)
              {
                featureCounter.uniPredPel += numberOfPels;
              }

              if (mv.hor == 0 && mv.ver == 0)
              {
                featureCounter.copyCUPel += numberOfPels;
              }
              if (mv.hor != 0 && mv.ver == 0)
              {
                featureCounter.fracPelHor += numberOfPels;
              }
              if (mv.hor == 0 && mv.ver != 0)
              {
                featureCounter.fracPelVer += numberOfPels;
              }
              if (mv.hor != 0 && mv.ver != 0)
              {
                featureCounter.fracPelBoth += numberOfPels;
              }
            }
          }
          else if (currPU.cu->affine)
          {
            if (currPU.interDir != 2 /* PRED_L1 */)
            {
              Mv                mv[3];
              const CMotionBuf &mb = currPU.getMotionBuf();
              mv[0]                = mb.at(0, 0).mv[REF_PIC_LIST_0];
              mv[1]                = mb.at(mb.width - 1, 0).mv[REF_PIC_LIST_0];
              mv[2]                = mb.at(0, mb.height - 1).mv[REF_PIC_LIST_0];
              mv[0].hor = mv[0].hor >= 0 ? (mv[0].hor + nOffset) >> nShift : -((-mv[0].hor + nOffset) >> nShift);
              mv[0].ver = mv[0].ver >= 0 ? (mv[0].ver + nOffset) >> nShift : -((-mv[0].ver + nOffset) >> nShift);
              mv[1].hor = mv[1].hor >= 0 ? (mv[1].hor + nOffset) >> nShift : -((-mv[1].hor + nOffset) >> nShift);
              mv[1].ver = mv[1].ver >= 0 ? (mv[1].ver + nOffset) >> nShift : -((-mv[1].ver + nOffset) >> nShift);
              mv[2].hor = mv[2].hor >= 0 ? (mv[2].hor + nOffset) >> nShift : -((-mv[2].hor + nOffset) >> nShift);
              mv[2].ver = mv[2].ver >= 0 ? (mv[2].ver + nOffset) >> nShift : -((-mv[2].ver + nOffset) >> nShift);

              if (currPU.interDir == 3)
              {
                featureCounter.biPredPel += numberOfPels;
              }
              else
              {
                featureCounter.uniPredPel += numberOfPels;
              }

              for (int iter = 0; iter < 3; iter++)
              {
                if (mv[iter].hor == 0 && mv[iter].ver == 0)
                {
                  featureCounter.affineCopyCUPel += numberOfPels;
                }
                if (mv[iter].hor != 0 && mv[iter].ver == 0)
                {
                  featureCounter.affineFracPelHor += numberOfPels;
                }
                if (mv[iter].hor == 0 && mv[iter].ver != 0)
                {
                  featureCounter.affineFracPelVer += numberOfPels;
                }
                if (mv[iter].hor != 0 && mv[iter].ver != 0)
                {
                  featureCounter.affineFracPelBoth += numberOfPels;
                }
              }
            }
            if (currPU.interDir != 1 /* PRED_L1 */)
            {
              Mv                mv[3];
              const CMotionBuf &mb = currPU.getMotionBuf();
              mv[0]                = mb.at(0, 0).mv[REF_PIC_LIST_1];
              mv[1]                = mb.at(mb.width - 1, 0).mv[REF_PIC_LIST_1];
              mv[2]                = mb.at(0, mb.height - 1).mv[REF_PIC_LIST_1];

              mv[0].hor = mv[0].hor >= 0 ? (mv[0].hor + nOffset) >> nShift : -((-mv[0].hor + nOffset) >> nShift);
              mv[0].ver = mv[0].ver >= 0 ? (mv[0].ver + nOffset) >> nShift : -((-mv[0].ver + nOffset) >> nShift);
              mv[1].hor = mv[1].hor >= 0 ? (mv[1].hor + nOffset) >> nShift : -((-mv[1].hor + nOffset) >> nShift);
              mv[1].ver = mv[1].ver >= 0 ? (mv[1].ver + nOffset) >> nShift : -((-mv[1].ver + nOffset) >> nShift);
              mv[2].hor = mv[2].hor >= 0 ? (mv[2].hor + nOffset) >> nShift : -((-mv[2].hor + nOffset) >> nShift);
              mv[2].ver = mv[2].ver >= 0 ? (mv[2].ver + nOffset) >> nShift : -((-mv[2].ver + nOffset) >> nShift);

              if (currPU.interDir != 3)
              {
                featureCounter.uniPredPel += numberOfPels;
              }

              for (int iter = 0; iter < 3; iter++)
              {
                if (mv[iter].hor == 0 && mv[iter].ver == 0)
                {
                  featureCounter.affineCopyCUPel += numberOfPels;
                }
                if (mv[iter].hor != 0 && mv[iter].ver == 0)
                {
                  featureCounter.affineFracPelHor += numberOfPels;
                }
                if (mv[iter].hor == 0 && mv[iter].ver != 0)
                {
                  featureCounter.affineFracPelVer += numberOfPels;
                }
                if (mv[iter].hor != 0 && mv[iter].ver != 0)
                {
                  featureCounter.affineFracPelBoth += numberOfPels;
                }
              }
            }
          }
        }
      }

      for (auto &currTU: CU::traverseTUs(currCU))
      {
        bool     m_notOnCounterGridWidth  = false;
        bool     m_notOnCounterGridHeight = false;
        SizeType currTUWIdx               = MAX_UINT;
        SizeType currTUHIdx               = MAX_UINT;
        currTUWIdx                        = floorLog2(currTU.Y().width);
        currTUHIdx                        = floorLog2(currTU.Y().height);
        if ((currTUWIdx <= MAX_CU_DEPTH + 1) && (currTUHIdx <= MAX_CU_DEPTH + 1))
        {
          if (currTU.Y().width != int(pow(2, currTUWIdx)))
          {
            m_notOnCounterGridWidth = true;
          }

          if (currTU.Y().height != int(pow(2, currTUHIdx)))
          {
            m_notOnCounterGridHeight = true;
          }

          if (currTU.cu->skip)
          {
            featureCounter.transformSkipBlocks[currTUWIdx][currTUHIdx]++;
            featureCounter.transformLumaSkipBlocks[currTUWIdx][currTUHIdx]++;
            if (m_notOnCounterGridHeight || m_notOnCounterGridWidth)
            {
              if (m_notOnCounterGridHeight)
              {
                featureCounter.transformSkipBlocks[currTUWIdx][currTUHIdx - 1]++;
                featureCounter.transformLumaSkipBlocks[currTUWIdx][currTUHIdx - 1]++;
              }

              if (m_notOnCounterGridWidth)
              {
                featureCounter.transformSkipBlocks[currTUWIdx - 1][currTUHIdx]++;
                featureCounter.transformLumaSkipBlocks[currTUWIdx - 1][currTUHIdx]++;
              }
            }
          }
          else
          {
            featureCounter.transformBlocks[currTUWIdx][currTUHIdx]++;
            featureCounter.transformLumaBlocks[currTUWIdx][currTUHIdx]++;
            if (m_notOnCounterGridHeight || m_notOnCounterGridWidth)
            {
              if (m_notOnCounterGridHeight)
              {
                featureCounter.transformBlocks[currTUWIdx][currTUHIdx - 1]++;
                featureCounter.transformLumaBlocks[currTUWIdx][currTUHIdx - 1]++;
              }

              if (m_notOnCounterGridWidth)
              {
                featureCounter.transformBlocks[currTUWIdx - 1][currTUHIdx]++;
                featureCounter.transformLumaBlocks[currTUWIdx - 1][currTUHIdx]++;
              }
            }
          }

          if (currTU.cu->lfnstIdx && currTU.mtsIdx[COMPONENT_Y] != MtsType::SKIP
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
              && (CS::isDualITree(*currTU.cs) ? true : isLuma(COMPONENT_Y)))
#else
              && (currTU.cu->isSepTree() ? true : isLuma(COMPONENT_Y)))
#endif
          {
            bool significantCoeff = false;
            for (int bufferScan = 0; bufferScan < currTU.lwidth() * currTU.lheight() && !significantCoeff; bufferScan++)
            {
              if (currTU.getCoeffs(ComponentID(0)).buf[bufferScan] != 0)
              {
                significantCoeff = true;
              }
            }

            if (significantCoeff)
            {
              if (currTU.Y().width >= 8 && currTU.Y().height >= 8)
              {
                featureCounter.transformLfnst8++;
              }
              else
              {
                featureCounter.transformLfnst4++;
              }
            }
          }

          int maxNumberOfCoeffs = 0;

          maxNumberOfCoeffs = currTU.Y().width * currTU.Y().height;
          if (currTU.cbf[COMPONENT_Y] == 0)
          {
            maxNumberOfCoeffs = 0;
          }

          for (int i = 0; i < maxNumberOfCoeffs; i++)
          {
            int counterCoeff = currTU.getCoeffs(COMPONENT_Y).buf[i];
            if (counterCoeff != 0)
            {
              featureCounter.nrOfCoeff++;

              if (counterCoeff < 0)
              {
                counterCoeff *= -1;
              }

              if (counterCoeff > 1)
              {
                featureCounter.coeffG1++;
              }

              counterCoeff--;   // taking account of the fact that n_coeffg1 has already been counted
              double ldVal = counterCoeff < 2 ? 0.0
                                              : floorLog2(counterCoeff)
                                                  + (2 * counterCoeff >= (3 << floorLog2(counterCoeff)) ? 0.585 : 0.0);
              featureCounter.valueOfCoeff += ldVal;
            }
          }
        }
      }
    }
  }

  for (auto &currCU: cs.traverseCUs(ctuArea, ChannelType::CHROMA))
  {
    SizeType cuCbWidthIdx  = floorLog2(currCU.Cb().width);
    SizeType cuCbHeightIdx = floorLog2(currCU.Cb().height);
    SizeType cuCrWidthIdx  = floorLog2(currCU.Cr().width);
    SizeType cuCrHeightIdx = floorLog2(currCU.Cr().height);
    
    if ((cuCbWidthIdx <= MAX_CU_DEPTH+1) && (cuCbHeightIdx <= MAX_CU_DEPTH+1) && (cuCrWidthIdx <= MAX_CU_DEPTH+1) && (cuCrHeightIdx <= MAX_CU_DEPTH+1))
    {
      if (currCU.predMode == MODE_INTRA)   // Intra-Mode
      {
        for (auto &currPU: CU::traversePUs(currCU))
        {
          SizeType chromaWidthIdx  = floorLog2(currPU.Cb().width);
          SizeType chromaHeightIdx = floorLog2(currPU.Cb().height);
          if ((chromaWidthIdx <= MAX_CU_DEPTH+1) && (chromaHeightIdx <= MAX_CU_DEPTH+1))
          {
            featureCounter.intraBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
            SizeType chromaPredDir = currPU.intraDir[ChannelType::CHROMA];
            // Intra Prediction Direction
            if (currCU.mipFlag)
            {
              featureCounter.intraMIPBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              featureCounter.intraChromaMIPBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
            }
            else
            {
              if (chromaPredDir == PLANAR_IDX)
              {
                featureCounter.intraChromaPlaBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir == DC_IDX)
              {
                featureCounter.intraChromaDcBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir == HOR_IDX || chromaPredDir == VER_IDX || chromaPredDir == DIA_IDX)
              {
                featureCounter.intraChromaHvdBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir < LM_CHROMA_IDX)
              {
                featureCounter.intraChromaAngBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }

              if (PU::isLMCMode(chromaPredDir))
              {
                featureCounter.intraChromaCrossCompBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
            }

            bool tempPDPC =
              (currPU.Cb().width >= MIN_TB_SIZEY && currPU.Cb().height >= MIN_TB_SIZEY) && isLuma(COMPONENT_Cb)
                ? currPU.multiRefIdx
                : false;
            if (tempPDPC)
            {
              featureCounter.intraPDPCBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              featureCounter.intraChromaPDPCBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
            }
          }
        }
      }

      if (currCU.predMode == MODE_INTRA)   // Intra-Mode
      {
        for (auto &currPU: CU::traversePUs(currCU))
        {
          SizeType chromaWidthIdx  = floorLog2(currPU.Cr().width);
          SizeType chromaHeightIdx = floorLog2(currPU.Cr().height);
          featureCounter.intraBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
          SizeType chromaPredDir = currPU.intraDir[ChannelType::CHROMA];
          if ((chromaWidthIdx <= MAX_CU_DEPTH + 1) && (chromaHeightIdx <= MAX_CU_DEPTH + 1))
          {
            if (currCU.mipFlag)
            {
              featureCounter.intraMIPBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              featureCounter.intraChromaMIPBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
            }
            else
            {
              if (chromaPredDir == PLANAR_IDX)
              {
                featureCounter.intraChromaPlaBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir == DC_IDX)
              {
                featureCounter.intraChromaDcBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir == HOR_IDX || chromaPredDir == VER_IDX || chromaPredDir == DIA_IDX)
              {
                featureCounter.intraChromaHvdBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
              else if (chromaPredDir < NUM_CHROMA_MODE)
              {
                featureCounter.intraChromaAngBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }

              if (PU::isLMCMode(chromaPredDir))
              {
                featureCounter.intraChromaCrossCompBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              }
            }
            bool tempPDPC =
              (currPU.Cr().width >= MIN_TB_SIZEY && currPU.Cr().height >= MIN_TB_SIZEY) && isLuma(COMPONENT_Cr)
                ? currPU.multiRefIdx
                : false;
            if (tempPDPC)
            {
              featureCounter.intraPDPCBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
              featureCounter.intraChromaPDPCBlockSizes[chromaWidthIdx][chromaHeightIdx]++;
            }
          }
        }
      }


      for (auto &currTU: CU::traverseTUs(currCU))
      {
        for (int m_compID = 1; m_compID < getNumberValidComponents(currTU.chromaFormat); m_compID++)
        {
          bool     m_notOnCounterGridWidth  = false;
          bool     m_notOnCounterGridHeight = false;
          SizeType currTUWIdx               = MAX_UINT;
          SizeType currTUHIdx               = MAX_UINT;
          if ((currTUWIdx <= MAX_CU_DEPTH+1) && (currTUHIdx <= MAX_CU_DEPTH+1))
          {
            if (m_compID == COMPONENT_Cb)
            {
              currTUWIdx = floorLog2(currTU.Cb().width);
              currTUHIdx = floorLog2(currTU.Cb().height);
              if (currTU.Cb().width != int(pow(2, currTUWIdx)))
              {
                m_notOnCounterGridWidth = true;
              }

              if (currTU.Cb().height != int(pow(2, currTUHIdx)))
              {
                m_notOnCounterGridHeight = true;
              }
            }
            else
            {
              currTUWIdx = floorLog2(currTU.Cr().width);
              currTUHIdx = floorLog2(currTU.Cr().height);
              if (currTU.Cr().width != int(pow(2, currTUWIdx)))
              {
                m_notOnCounterGridWidth = true;
              }

              if (currTU.Cr().height != int(pow(2, currTUHIdx)))
              {
                m_notOnCounterGridHeight = true;
              }
            }

            if (currTU.cu->skip)
            {
              featureCounter.transformSkipBlocks[currTUWIdx][currTUHIdx]++;
              featureCounter.transformChromaSkipBlocks[currTUWIdx][currTUHIdx]++;
              if (m_notOnCounterGridHeight || m_notOnCounterGridWidth)
              {
                if (m_notOnCounterGridHeight)
                {
                  featureCounter.transformSkipBlocks[currTUWIdx][currTUHIdx - 1]++;
                  featureCounter.transformChromaSkipBlocks[currTUWIdx][currTUHIdx - 1]++;
                }

                if (m_notOnCounterGridWidth)
                {
                  featureCounter.transformSkipBlocks[currTUWIdx - 1][currTUHIdx]++;
                  featureCounter.transformChromaSkipBlocks[currTUWIdx - 1][currTUHIdx]++;
                }
              }
            }
            else
            {
              featureCounter.transformBlocks[currTUWIdx][currTUHIdx]++;
              featureCounter.transformChromaBlocks[currTUWIdx][currTUHIdx]++;
              if (m_notOnCounterGridHeight || m_notOnCounterGridWidth)
              {
                if (m_notOnCounterGridHeight)
                {
                  featureCounter.transformBlocks[currTUWIdx][currTUHIdx - 1]++;
                  featureCounter.transformChromaBlocks[currTUWIdx][currTUHIdx - 1]++;
                }

                if (m_notOnCounterGridWidth)
                {
                  featureCounter.transformBlocks[currTUWIdx - 1][currTUHIdx]++;
                  featureCounter.transformChromaBlocks[currTUWIdx - 1][currTUHIdx]++;
                }
              }
            }

            if (currTU.cu->lfnstIdx && currTU.mtsIdx[m_compID] != MtsType::SKIP
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
                && (CS::isDualITree(*currTU.cs) ? true : isLuma(COMPONENT_Cr)))
#else
                && (currTU.cu->isSepTree() ? true : isLuma(COMPONENT_Cr)))
#endif
            {
              bool significantCoeff = false;
              if (m_compID == COMPONENT_Cb)
              {
                for (int bufferScan = 0;
                     bufferScan < currTU.Cb().width * currTU.Cb().height && significantCoeff == false; bufferScan++)
                {
                  if (currTU.getCoeffs(ComponentID(m_compID)).buf[bufferScan] != 0)
                  {
                    significantCoeff = true;
                  }
                }
              }
              else
              {
                for (int bufferScan = 0;
                     bufferScan < currTU.Cr().width * currTU.Cr().height && significantCoeff == false; bufferScan++)
                {
                  if (currTU.getCoeffs(ComponentID(m_compID)).buf[bufferScan] != 0)
                  {
                    significantCoeff = true;
                  }
                }
              }

              if (significantCoeff)
              {
                if (currTU.Cb().width >= 8 && currTU.Cb().height >= 8)
                {
                  featureCounter.transformLfnst8++;
                }
                else
                {
                  featureCounter.transformLfnst4++;
                }
              }
            }

            int maxNumberOfCoeffs = 0;
            if (m_compID == COMPONENT_Y)
            {
              maxNumberOfCoeffs = currTU.Y().width * currTU.Y().height;
              if (currTU.cbf[COMPONENT_Y] == 0)
              {
                maxNumberOfCoeffs = 0;
              }
            }
            else if (m_compID == COMPONENT_Cb)
            {
              maxNumberOfCoeffs = currTU.Cb().width * currTU.Cb().height;
              if (currTU.cbf[COMPONENT_Cb] == 0)
              {
                maxNumberOfCoeffs = 0;
              }
            }
            else
            {
              maxNumberOfCoeffs = currTU.Cr().width * currTU.Cr().height;
              if (currTU.cbf[COMPONENT_Cr] == 0)
              {
                maxNumberOfCoeffs = 0;
              }
            }

            for (int i = 0; i < maxNumberOfCoeffs; i++)
            {
              int counterCoeff = currTU.getCoeffs((ComponentID) m_compID).buf[i];

              if (counterCoeff != 0)
              {
                featureCounter.nrOfCoeff++;

                if (counterCoeff < 0)   // abs val
                {
                  counterCoeff *= -1;
                }

                if (counterCoeff > 1)
                {
                  featureCounter.coeffG1++;
                }

                counterCoeff--;   // taking account of the fact that n_coeffg1 has already been counted
                double ldVal =
                  counterCoeff < 2
                    ? 0.0
                    : floorLog2(counterCoeff) + (2 * counterCoeff >= (3 << floorLog2(counterCoeff)) ? 0.585 : 0.0);
                featureCounter.valueOfCoeff += ldVal;
              }
            }
          }
        }
      }
    }
  }
}
#endif



uint32_t getLfnstIntraMode(int wideAngPredMode)
{
  uint32_t intraMode;
  if (wideAngPredMode < 0)
  {
    intraMode = (uint32_t) (wideAngPredMode + (NUM_EXT_LUMA_MODE >> 1) + NUM_LUMA_MODE);
  }
  else if (wideAngPredMode >= NUM_LUMA_MODE)
  {
    intraMode = (uint32_t) (wideAngPredMode + (NUM_EXT_LUMA_MODE >> 1));
  }
  else
  {
    intraMode = (uint32_t) wideAngPredMode;
  }
  return intraMode;
}
// Use LFNST mode as input
bool getTransposeFlag( uint32_t intraMode )
{
  return ( ( intraMode >= NUM_LUMA_MODE ) && ( intraMode >= ( NUM_LUMA_MODE + ( NUM_EXT_LUMA_MODE >> 1 ) ) ) ) ||
         ( ( intraMode <  NUM_LUMA_MODE ) && ( intraMode >  DIA_IDX ) );
}

#if JVET_W0119_LFNST_EXTENSION
bool getUseLfnst8(int width, int height) { return (width >= 8) && (height >= 8); }

bool getUseLfnst16(int width, int height) { return (width >= 16) && (height >= 16); }
#endif

#if JVET_W0119_LFNST_EXTENSION
int getLfnstMatrixDim(int width, int height, bool lfnstExtFlag)
#else
int getLfnstMatrixDim(int width, int height)
#endif
{
  int dimension = 16;

#if JVET_W0119_LFNST_EXTENSION
  if (lfnstExtFlag)
  {
    dimension = (width == 8 && height == 8) ? 16 : (getUseLfnst8(width, height) ? 32 : 16);

    if (getUseLfnst16(width, height))
    {
      dimension = L16H;
    }
  }
  else // vvc lfnst
#endif
  {
    dimension = ((width == 4 && height == 4) || (width == 8 && height == 8)) ? 8 : 16;
  }

  return dimension;
}

#if JVET_AC0130_NSPT
int getNsptMatrixDim(int width, int height)
{
  int dimension = ( width == 8 && height == 8 ) ? 32 : ( ( ( width == 4 && height == 8 ) || ( width == 8 && height == 4 ) ) ? 20 : 16 );

  dimension = ( ( width == 4 && height == 16 ) || ( width == 16 && height == 4 ) ) ? 24 : ( ( ( width == 8 && height == 16 ) || ( width == 16 && height == 8 ) ) ? 40 : dimension );

#if JVET_AE0086_LARGE_NSPT
  dimension = ( ( width == 4 && height == 32 ) || ( width == 32 && height == 4 ) ) ? 20 : ( ( ( width == 8 && height == 32 ) || ( width == 32 && height == 8 ) ) ? 24 : dimension );
#endif

  return dimension;
}
#endif

#if JVET_Z0135_TEMP_CABAC
bool storeContexts(const Slice* slice, const int ctuXPosInCtus, const int ctuYPosInCtus)
{
  if (slice->getSPS()->getTempCabacInitMode() && !slice->isIntra())
  {
    const PreCalcValues& pcv = *slice->getPPS()->pcv;
    const int             ctuRsAddr = ctuXPosInCtus + ctuYPosInCtus * pcv.widthInCtus;
    return ctuRsAddr == pcv.sizeInCtus - 1;
  }
  return false;
}
#endif

#if TMRL
bool CU::allowTmrl(const CodingUnit& cu)
{
  bool bReorder = true;
  if (!cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType) || cu.bdpcmMode != BdpcmMode::NONE
    || !cu.cs->sps->getUseTmrl() || MRL_NUM_REF_LINES <= 2 || cu.timdFlag
#if DIMD && !JVET_AJ0249_NEURAL_NETWORK_BASED
    || cu.dimdFlag
#endif
#if SGPM
    || cu.sgpmFlag
#endif
#if JVET_AK0059_MDIP
    || cu.mdipFlag
#endif
    )
  {
    bReorder = false;
  }

#if JVET_AH0065_RELAX_LINE_BUFFER
 bool isFirstLineOfCtu = cu.block(COMPONENT_Y).y == 0;
#else
  bool isFirstLineOfCtu = (((cu.block(COMPONENT_Y).y) & ((cu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#endif
  if (isFirstLineOfCtu)
  {
    bReorder = false;
  }

  return bReorder;
}
#if PDP
int getPDPPredMode(const SizeType& width, const SizeType& height, const uint8_t& uiMode, const bool includedMode[])
{
  if (uiMode < 2)
  {
    return uiMode;
  }

  if (width <= 16 && height <= 16)
  {
    if (g_sBlkPdpMode[uiMode] && !includedMode[uiMode])
    {
      return uiMode;
    }
    const int& k       = ((uiMode - 2) + 1) >> 1;
    int        pdpMode = (k << 1) + 2;
    if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
    {
      return pdpMode;
    }
    if (k > 0)
    {
      pdpMode = ((k - 1) << 1) + 2;
      if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
      {
        return pdpMode;
      }
    }
    pdpMode = ((k + 1) << 1) + 2;
    if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
    {
      return pdpMode;
    }
  }
  else
  {
    if (g_bBlkPdpMode[uiMode] && !includedMode[uiMode])
    {
      return uiMode;
    }
    const int& k       = ((uiMode - 2) + 3) >> 2;
    int        pdpMode = (k << 2) + 2;
    if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
    {
      return pdpMode;
    }
    if (k > 0)
    {
      pdpMode = ((k - 1) << 2) + 2;
      if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
      {
        return pdpMode;
      }
    }
    pdpMode = ((k + 1) << 2) + 2;
    if (pdpMode >= 0 && pdpMode < NUM_LUMA_MODE && !includedMode[pdpMode])
    {
      return pdpMode;
    }
  }
  return uiMode;
};
#endif
int getSpatialIpm(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    bool planarDisable,
#endif
  const PredictionUnit& pu, uint8_t* spatialIpm, const int maxCands
  , bool extPrecision
#if PDP
  , const bool& pdpRefAvailable
  , const bool& mpmSort
#endif
#if JVET_AD0085_MPM_SORTING || PDP
  , IntraPrediction* pIntraPred /* = nullptr*/
#endif
)
{
  bool includedMode[EXT_VDIA_IDX + 1]{ false };
  includedMode[PLANAR_IDX] = true;
  const CompArea& area = pu.block(COMPONENT_Y);
  const Position topLeft = area.topLeft();
  int numCand = 0;
  const ChannelType channelType = ChannelType::LUMA;
#if PDP
  const SizeType& width      = pu.lwidth();
  const SizeType& height     = pu.lheight();
  const int sizeIdx          = pdpRefAvailable ? getPdpSizeIdx( pu.lumaSize() ) : -1;
  bool            allPDPMode = true;

#if JVET_AL0125_IMPROVEMENT_ON_MPM
  if (pdpRefAvailable&&!planarDisable)
#else
  if (pdpRefAvailable)
#endif
  {
    spatialIpm[numCand++] = PLANAR_IDX;
  }
#endif
  auto getIpm = [&](Position pos) -> void
  {
    if (numCand >= maxCands)
    {
      return;
    }
    const PredictionUnit* neighborPu = pu.cs->getPURestricted(pos, pu, channelType);
    if (neighborPu)
    {
      CHECK(!neighborPu->cu, "Couldn't find CU associated with PU");
      const CodingUnit& neighborCu = *neighborPu->cu;
      bool found = false;

      if (CU::isIntra(neighborCu))
      {
        auto neighborMode = PU::getIntraDirLuma(*neighborPu
#if SGPM
          , 0
#endif
#if TIMD || TMRL
          , extPrecision
#endif
        );
#if SGPM
        if (neighborCu.sgpmFlag)
        {
          const SgpmInfo sgpmInfo = neighborCu.sgpmList[neighborCu.sgpmIdx];
#if RSGPM
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          neighborMode = PU::isRegressionSgpm(*neighborPu) ? neighborCu.sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[sgpmInfo.splitDir]].angleIdx];
#else
          neighborMode = PU::isRegressionSgpm(*neighborPu) ? neighborCu.sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[sgpmInfo.splitDir].angleIdx];
#endif
#else
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          neighborMode = g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[sgpmInfo.splitDir]].angleIdx];
#else
          neighborMode = g_geoAngle2IntraAng[g_geoParams[sgpmInfo.splitDir].angleIdx];
#endif
#endif
        }
#endif

        spatialIpm[numCand] = neighborMode;

        found = true;
      }
#if PDP
      if (pdpRefAvailable && found)
      {
        spatialIpm[numCand] = getPDPPredMode(width, height, spatialIpm[numCand], includedMode);
      }
#endif 
      if (found && !includedMode[spatialIpm[numCand]])
      {
          if (!includedMode[spatialIpm[numCand]])
          {
#if PDP
            if (pdpRefAvailable)
            {
              allPDPMode &= g_pdpFilters[spatialIpm[numCand]][sizeIdx] != nullptr;
            }
#endif
            includedMode[spatialIpm[numCand++]] = true;
          }
      }
    }
  };
  #if JVET_AL0125_IMPROVEMENT_ON_MPM
  #if SECONDARY_MPM
  //adding dimd modes
  if (pu.cu->slice->getSPS()->getUseDimd())
  {
    if (pu.cu->dimdInfo.dimdModes[0] != -1 && numCand < maxCands)
    {
      auto currMode = pu.cu->dimdInfo.dimdModes[0];
      if (extPrecision)
      {
        currMode = MAP67TO131(currMode);
      }
      spatialIpm[numCand] = currMode;
#if PDP
      if (pdpRefAvailable)
      {
        spatialIpm[numCand] = getPDPPredMode(width, height, spatialIpm[numCand], includedMode);
      }
#endif 
      if (!includedMode[spatialIpm[numCand]])
      {
#if PDP
        if (pdpRefAvailable)
        {
          allPDPMode &= g_pdpFilters[spatialIpm[numCand]][sizeIdx] != nullptr;
        }
#endif
        includedMode[spatialIpm[numCand++]] = true;
      }
    }
   for(int i=0;i<2;i++) 
   {
    if (pu.cu->dimdInfo.dimdModes[i] != -1 && numCand < maxCands)
    {
      auto currMode = pu.cu->dimdInfo.dimdModes[i];
      if (extPrecision)
      {
        currMode = MAP67TO131(currMode);
      }
      spatialIpm[numCand] = currMode;
#if PDP
      if (pdpRefAvailable)
      {
        spatialIpm[numCand] = getPDPPredMode(width, height, spatialIpm[numCand], includedMode);
      }
#endif
      if (!includedMode[spatialIpm[numCand]])
      {
#if PDP
        if (pdpRefAvailable)
        {
          allPDPMode &= g_pdpFilters[spatialIpm[numCand]][sizeIdx] != nullptr;
        }
#endif
        includedMode[spatialIpm[numCand++]] = true;
      }
    }
   }
  }
#endif
#endif
  // add spatial positions
  getIpm(topLeft.offset(-1, pu.Y().height - 1));
  getIpm(topLeft.offset(pu.Y().width - 1, -1));
  getIpm(topLeft.offset(-1, -1));
  getIpm(topLeft.offset(pu.Y().width, -1));
  getIpm(topLeft.offset(-1, pu.Y().height));
#if !JVET_AL0125_IMPROVEMENT_ON_MPM
#if SECONDARY_MPM && DIMD
  //adding dimd modes
  if (pu.cu->slice->getSPS()->getUseDimd())
  {
    if (pu.cu->dimdInfo.dimdModes[0] != -1 && numCand < maxCands)
    {
      auto currMode = pu.cu->dimdInfo.dimdModes[0];
      if (extPrecision)
      {
        currMode = MAP67TO131(currMode);
      }
      spatialIpm[numCand] = currMode;
#if PDP
      if (pdpRefAvailable)
      {
        spatialIpm[numCand] = getPDPPredMode(width, height, spatialIpm[numCand], includedMode);
      }
#endif
      if (!includedMode[spatialIpm[numCand]])
      {
#if PDP
        if (pdpRefAvailable)
        {
          allPDPMode &= g_pdpFilters[spatialIpm[numCand]][sizeIdx] != nullptr;
        }
#endif
        includedMode[spatialIpm[numCand++]] = true;
      }
    }

    if (pu.cu->dimdInfo.dimdModes[1] != -1 && numCand < maxCands)
    {
      auto currMode = pu.cu->dimdInfo.dimdModes[1];
      if (extPrecision)
      {
        currMode = MAP67TO131(currMode);
      }
      spatialIpm[numCand] = currMode;
#if PDP
      if (pdpRefAvailable)
      {
        spatialIpm[numCand] = getPDPPredMode(width, height, spatialIpm[numCand], includedMode);
      }
#endif
      if (!includedMode[spatialIpm[numCand]])
      {
#if PDP
        if (pdpRefAvailable)
        {
          allPDPMode &= g_pdpFilters[spatialIpm[numCand]][sizeIdx] != nullptr;
        }
#endif
        includedMode[spatialIpm[numCand++]] = true;
      }
    }
  }
#endif
#endif

  // non-adjacent spatial candidates
  int offsetX = 0;
  int offsetY = 0;
  const int numNACandidate[4] = { 3, 5, 5, 5 };
  const int idxMap[4][5] = { { 0, 1, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 },{ 0, 1, 2, 3, 4 } };
  for (int iDistanceIndex = 0; iDistanceIndex < NADISTANCE_LEVEL; iDistanceIndex++)
  {
    const int iNADistanceHor = pu.Y().width * (iDistanceIndex + 1);
    const int iNADistanceVer = pu.Y().height * (iDistanceIndex + 1);

    for (int iNASPIdx = 0; iNASPIdx < numNACandidate[iDistanceIndex]; iNASPIdx++)
    {
      switch (idxMap[iDistanceIndex][iNASPIdx])
      {
      case 0:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height + iNADistanceVer - 1; break;
      case 1:offsetX = pu.Y().width + iNADistanceHor - 1; offsetY = -iNADistanceVer - 1; break;
      case 2:offsetX = pu.Y().width >> 1;   offsetY = -iNADistanceVer - 1;    break;
      case 3:offsetX = -iNADistanceHor - 1; offsetY = pu.Y().height >> 1; break;
      case 4:offsetX = -iNADistanceHor - 1; offsetY = -iNADistanceVer - 1;    break;
      default: THROW("error!"); break;
      }
      getIpm(topLeft.offset(offsetX, offsetY));
    }
  }

#if JVET_AD0085_MPM_SORTING
  if (pIntraPred
#if PDP
      && mpmSort
#endif
      && numCand > ((pu.cs->slice->getSliceType() == I_SLICE) ? NUM_PRIMARY_MOST_PROBABLE_MODES - 1 : 1))
  {
    pIntraPred->deriveMPMSorted(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      planarDisable,
#endif    
      pu, spatialIpm, numCand, 0
#if PDP
    , pdpRefAvailable, allPDPMode
#endif
    );
  }
#endif


  CHECK(numCand > maxCands, "");

  return numCand;
}

void fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM 
  const bool& mpmSort,
  bool planarDisable,
#endif
     const PredictionUnit& pu, uint8_t* mpm, const int maxCands, const int numCand, bool extPrecision
#if PDP
   , const bool& pdpRefAvailable
#endif
)
{
  if (numCand >= maxCands)
  {
    return;
  }  
#if PDP
  const SizeType& width  = pu.lwidth();
  const SizeType& height = pu.lheight();
#endif 
  bool includedMode[EXT_VDIA_IDX + 1]{ false };
  CHECK(numCand > maxCands, "");
  int idx = 0;
  for (; idx < numCand; idx++)
  {
    includedMode[mpm[idx]] = true;
  }

  // make sure the planar mode in the mpm list
#if PDP
  #if JVET_AL0125_IMPROVEMENT_ON_MPM
  if (!planarDisable && pdpRefAvailable && !includedMode[PLANAR_IDX]) 
#else
  if (pdpRefAvailable && !includedMode[PLANAR_IDX])
#endif
  {
    includedMode[PLANAR_IDX] = true;
    mpm[idx++]               = PLANAR_IDX;
  }
#endif
  const int currNumCands = idx;
  const int offset = extPrecision ? EXT_VDIA_IDX - 5 : NUM_LUMA_MODE - 6;
  const int mod          = offset + 3;
  for (int i = 0; i < currNumCands; i++)
  {
    if (mpm[i] <= DC_IDX)
    {
      continue;
    }
    for (int deltaAngular = 0; deltaAngular < 4; deltaAngular++)
    {
      if (idx < maxCands)
      {
        auto mode = ((mpm[i] + offset - deltaAngular) % mod) + 2; 
#if PDP
        if (pdpRefAvailable)
        {
          mode = getPDPPredMode(width, height, mode, includedMode);
        }
#endif
        if (!includedMode[mode])
        {
          includedMode[mode] = true;
          mpm[idx++] = mode;
        }
      }

      if (idx < maxCands)
      {
        auto mode = ((mpm[i] - 1 + deltaAngular) % mod) + 2;
#if PDP
        if (pdpRefAvailable)
        {
          mode = getPDPPredMode(width, height, mode, includedMode);
        }
#endif
        if (!includedMode[mode])
        {
          includedMode[mode] = true;
          mpm[idx++] = mode;
        }
      }
    }
  }

#if JVET_AL0125_IMPROVEMENT_ON_MPM
  uint8_t mpmDefault[] = { DC_IDX, VER_IDX, HOR_IDX, VER_IDX - 4, VER_IDX + 4, 14, 22, 42, 58, 10, 26,
                          38, 62, 6, 30, 34, 66, 2, 48, 52, 16, 20 };
#else
  uint8_t mpmDefault[] = { DC_IDX, VER_IDX, HOR_IDX, VER_IDX - 4, VER_IDX + 4, 14, 22, 42, 58, 10, 26,
                            38, 62, 6, 30, 34, 66, 2, 48, 52, 16 };
#endif
  for (int i = 0; idx < maxCands; i++)
  {
    auto mode = mpmDefault[i];
    if (extPrecision)
    {
      mode = MAP67TO131(mode);
    }
    if (!includedMode[mode])
    {
      includedMode[mode] = true;
      mpm[idx++] = mode;
    }
  }
  CHECK(idx != maxCands, "");
}

void fillNonMPMList(uint8_t* mpm, uint8_t* nonMpm
#if PDP
                  , const PredictionUnit& pu, const bool& pdpRefAvailable
#elif JVET_AK0059_MDIP
                  , const PredictionUnit& pu
#endif
)
{
#if PDP
  const SizeType& width  = pu.lwidth();
  const SizeType& height = pu.lheight();
#endif
  bool includedMode[EXT_VDIA_IDX + 1]{ false };
  for (int i = 0; i < NUM_MOST_PROBABLE_MODES; i++)
  {
    auto mode = mpm[i];
    includedMode[mode] = true;
    CHECK(mode < PLANAR_IDX || mode >= NUM_LUMA_MODE, "");
  }

  int numNonMPM = 0;
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
#if PDP
    if (pdpRefAvailable)
    {
      auto pdpMode = getPDPPredMode(width, height, i, includedMode);
      if (!includedMode[pdpMode] && numNonMPM < NUM_NON_MPM_MODES)
      {
        nonMpm[numNonMPM++]   = pdpMode;
        includedMode[pdpMode] = true;
      }
    }
#endif
    if (!includedMode[i] && numNonMPM < NUM_NON_MPM_MODES)
    {
      nonMpm[numNonMPM++] = i;
#if PDP
      includedMode[i] = true;
#endif
    }
  }
  CHECK(numNonMPM != NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES, "");
}
#endif

#if TMRL_CHROMA
bool PU::hasChromaTmrl(const PredictionUnit& pu)
{
  if (CS::isDualITree(*pu.cs))
  {
    bool hasChromaTmrl = true;
    int aboveLines = pu.block(COMPONENT_Cb).y;
    if (aboveLines < 4)
    {
      hasChromaTmrl = false;
    }
    return hasChromaTmrl;
  }
  return false;
}
#endif


#if AMVP_MERGE_MODE
bool PU::checkIsValidMergeMvCand(const PredictionUnit &pu, const int8_t mergeRefIdx[NUM_REF_PIC_LIST_01])
{
  if (pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1])
  {
    if (mergeRefIdx[pu.amvpMergeModeFlag[REF_PIC_LIST_0] ? 0 : 1] < 0)
    {
      return false;
    }
    return pu.cu->slice->getAmvpMergeModeValidCandPair(pu.amvpMergeModeFlag[REF_PIC_LIST_0] ? mergeRefIdx[0] : pu.refIdx[0],
      pu.amvpMergeModeFlag[REF_PIC_LIST_0] ? pu.refIdx[1] : mergeRefIdx[1]);
  }
  return true;
}

bool PU::isAmvpMergeMode(const PredictionUnit &pu)
{
  return pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1];
}
#endif

#if JVET_AK0059_MDIP
bool CU::allowMdip(const CodingUnit& cu)
{
  bool allowMdip = true;
  if (!cu.Y().valid() || !isLuma(cu.chType) || !cu.cs->sps->getUseMdip())
  {
    allowMdip = false;
  }
  if (cu.lwidth() * cu.lheight() > 1024)
  {
    allowMdip = false;
  }
  return allowMdip;
}
#endif

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
void PU::refineTmvpGetInterMergeSubPuMvpCand(InterPrediction* refineTmvpInterPred, const PredictionUnit &pu, MergeCtx& mrgCtx,
    RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams, int idxSbTmvpParams)
{
  CHECK(idxSbTmvpParams != 0, "this is not possible");
  if (refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpValid == false)
  {
    return;
  }
  const Slice &slice  = *pu.cs->slice;
  bool        bBSlice = slice.isInterB();
  int        col      = refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpCol;
  int sbTmvpType      = refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpSbTmvpType;
  int fixRefIdx       = refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpFixRefIdx;
  int subIdx          = refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpSubIdx;
  bool isRefined      = refineTmvpSbTmvpParams[idxSbTmvpParams].refineTmvpIsRefined;
  Position puPos      = pu.lumaPos();
  Size puSize         = pu.lumaSize();

  CHECK(fixRefIdx != 0, "this is not possible");
  CHECK(subIdx != 0, "this is not possible");
  CHECK(isRefined != false, "this is not possible");
  MotionBuf* mb = &(mrgCtx.subPuMvpMiBuf);

  int refineTmvpOrgInputRefIdx = 0;
#if JVET_AI0183_MVP_EXTENSION && TODO // aspect 2
  if( fixRefIdx == 2)
  {
    refineTmvpOrgInputRefIdx = -2;
  }
#endif
  int refineTmvpSbTmvpSubParamsIdx = idxSbTmvpParams * (puSize.area() >> 4);
  Mv refineTmvpColMv;
  for (int y = puPos.y; y < puPos.y + puSize.height; y += 4)
  {
    for (int x = puPos.x; x < puPos.x + puSize.width; x += 4)
    {
      for (unsigned currRefListId = 0; currRefListId < (bBSlice ? 2 : 1); currRefListId++)
      {
        if (refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[currRefListId] != REF_PIC_LIST_X)
        {
          int refineTmvpInputRefIdx = refineTmvpOrgInputRefIdx;//, refineTmvpTargetRefIdx = refineTmvpOrgTargetRefIdx;
          int refineTmvpTargetRefIdx = refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubTargetRefIdx[currRefListId];
          Position refineTmvpCurPos(refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[currRefListId][0],
                            refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubPosition[currRefListId][1]);
          refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(true/*refineTmvpIsSbTmvp*/, pu, refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubRefList[currRefListId],
                                  refineTmvpCurPos, refineTmvpColMv, refineTmvpInputRefIdx, true, col, &refineTmvpTargetRefIdx, sbTmvpType,
                                  refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPicList[currRefListId],
                                  refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubColRefPOC[currRefListId],
                                  *(refineTmvpSbTmvpSubParams[refineTmvpSbTmvpSubParamsIdx].refineTmvpSubMi[currRefListId]));
          mb->subBuf(g_miScaling.scale(Position{ x, y } -pu.lumaPos()), g_miScaling.scale(Size(4, 4))).buf->mv[currRefListId] = refineTmvpColMv;
          CHECK(mb->subBuf(g_miScaling.scale(Position{ x, y } -pu.lumaPos()), g_miScaling.scale(Size(4, 4))).buf->refIdx[currRefListId] != refineTmvpTargetRefIdx, "this is not possible");
        }
      }
      refineTmvpSbTmvpSubParamsIdx++;
    }
  }
}
#endif

#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
bool CU::hasAffineNb(const CodingUnit& cu)
{
  int affineNb = 0;
  Position pos[7] =
  {
    cu.lumaPos().offset(-1, 0),
    cu.lumaPos().offset(0, -1),
    cu.lumaPos().offset(-1, -1),
    cu.lumaPos().offset(cu.lwidth() - 1, -1),
    cu.lumaPos().offset(cu.lwidth(), -1),
    cu.lumaPos().offset(-1, cu.lheight() - 1),
    cu.lumaPos().offset(-1, cu.lheight())
  };
  for (int i = 0; i < 7; i++)
  {
    const CodingUnit* cuNb = cu.cs->getCURestricted(pos[i], cu, ChannelType::LUMA);
    affineNb += (cuNb && (cuNb->affine
#if GPM_EXTENSION
      || (cuNb->geoFlag && (cuNb->firstPU->gpmAffFlag[0] || cuNb->firstPU->gpmAffFlag[1]))
#endif
      )) ? 1 : 0;
    if (affineNb)
    {
      return true;
    }
  }

  int offsetX = 0;
  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = cu.lwidth() >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = cu.lheight() >> 1;

  const int numNACandidate = 5;
  const int idxMap[5] = { 0, 1, 2, 3, 4 };
  int iDistanceIndex = 0;
  const int iNADistanceHor = cu.lwidth() * (iDistanceIndex + 1);
  const int iNADistanceVer = cu.lheight() * (iDistanceIndex + 1);

  for (int iNASPIdx = 0; iNASPIdx < numNACandidate; iNASPIdx++)
  {
    switch (idxMap[iNASPIdx])
    {
    case 0:offsetX = offsetX0 = -iNADistanceHor - 1;               offsetY = offsetY0 = cu.lheight() + iNADistanceVer - 1; break;
    case 1:offsetX = offsetX1 = cu.lwidth() + iNADistanceHor - 1; offsetY = offsetY1 = -iNADistanceVer - 1;                break;
    case 2:offsetX = offsetX2;                                     offsetY = offsetY1;                                     break;
    case 3:offsetX = offsetX0;                                     offsetY = offsetY2;                                     break;
    case 4:offsetX = offsetX0;                                     offsetY = offsetY1;                                     break;
    case 5:offsetX = -1;                                           offsetY = offsetY0;                                     break;
    case 6:offsetX = offsetX1;                                     offsetY = -1;                                           break;
    case 7:offsetX = offsetX0 >> 1;                                offsetY = offsetY0;                                     break;
    case 8:offsetX = offsetX1;                                     offsetY = offsetY1 >> 1;                                break;
    default: printf("error!"); exit(0); break;
    }
    const CodingUnit* cuNb = cu.cs->getCURestricted(cu.lumaPos().offset(offsetX, offsetY), cu, ChannelType::LUMA);
    affineNb += (cuNb && (cuNb->affine
#if GPM_EXTENSION
      || (cuNb->geoFlag && (cuNb->firstPU->gpmAffFlag[0] || cuNb->firstPU->gpmAffFlag[1]))
#endif
      )) ? 1 : 0;
    if (affineNb)
    {
      return true;
    }
  }

  return false;
}
bool CU::isAffineAllowed(const CodingUnit& cu)
{
  if ((cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8 && (cu.lumaSize().width * cu.lumaSize().height >= 128)) ||
    (cu.lumaSize().width * cu.lumaSize().height >= 32 && CU::hasAffineNb(cu)))
  {
    return true;
  }
  return false;
}
bool CU::affineCtxInc(const CodingUnit& cu)
{
  if (!(cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8 && (cu.lumaSize().width * cu.lumaSize().height >= 128)))
  {
    return true;
  }
  return false;
}
#endif

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
bool PU::isAffBMMergeFlagCoded(const PredictionUnit& pu)
{
  if (pu.cs->slice->getSPS()->getUseDMVR()
    && pu.cs->slice->getUseAffineBM()
    && !pu.cs->slice->getCheckLDC()
    )
  {
    return (AFFINE_ADAPTIVE_DMVR_MAX_CAND > 0);
  }
  return false;
}
bool PU::checkBDMVR4Affine(const PredictionUnit& pu)
{
  //TODO, for now, just let it return true
  return true;

  // Different conditions for square and rectangular shapes
  if (pu.lwidth() == pu.lheight())
  {
    const int base32 = ((uint32_t)(pu.cs->picture->lwidth() * pu.cs->picture->lheight() * 0.00003546 + 55)) >> 5;
    const int maxSquareCuSizeABDMVR = std::max(32, std::min(base32 << 5, 256));

    if (pu.lwidth() > maxSquareCuSizeABDMVR)
    {
      return false;
    }
  }
  else
  {
    const int maxRectCuSizebase32 = ((uint32_t)(pu.cs->picture->lwidth() * pu.cs->picture->lheight() * 0.00001722 + 95)) >> 5;
    const int maxRectCuSizeABDMVR = std::max(32, std::min(maxRectCuSizebase32 << 5, 128));
    const int maxRectCuSizeRatiobase32 = ((uint32_t)(pu.cs->picture->lwidth() * pu.cs->picture->lheight() * 0.00000090 + 15)) >> 3;
    const int maxRectCuSizeRatio = std::max(8, std::min(maxRectCuSizeRatiobase32 << 3, 16));
    uint32_t maxLength = std::max(pu.lwidth(), pu.lheight());
    uint32_t minLength = std::min(pu.lwidth(), pu.lheight());

    if (maxLength > maxRectCuSizeABDMVR)
    {
      return false;
    }
    if (maxLength / minLength >= maxRectCuSizeRatio)
    {
      return false;
    }
  }
  return true;
}
void PU::getBMAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    InterPrediction* refineTmvpInterPred,
#endif
    const PredictionUnit& pu, AffineMergeCtx& affineBMMergeCtx, int mrgCandIdx)
{
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpTmvpFirstPassParams refineTmvpFirstPassParams;
  refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
  const CodingStructure& cs = *pu.cs;
  const Slice& slice = *pu.cs->slice;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool allowAltModel = true;
#endif
  const uint32_t maxNumAffineMergeCand = AFFINE_ADAPTIVE_DMVR_INIT_SIZE;

  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
#if GDR_ENABLED
  const bool isEncodeGdrClean =
    pu.cs->sps->getGDREnabledFlag() && pu.cs->pcv->isEncoder
    && ((pu.cs->picture->gdrParam.inGdrInterval && pu.cs->isClean(pu.Y().topRight(), ChannelType::LUMA))
      || (pu.cs->picture->gdrParam.verBoundary == -1));
#endif
  for ( int i = 0; i < maxNumAffineMergeCand; i++ )
  {
    for ( int mvNum = 0; mvNum < 3; mvNum++ )
    {
      affineBMMergeCtx.mvFieldNeighbours[i][mvNum][0].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[i][mvNum][1].setMvField(Mv(), -1);
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        affineBMMergeCtx.mvSolid[i][mvNum][0] = true;
        affineBMMergeCtx.mvSolid[i][mvNum][1] = true;
        affineBMMergeCtx.mvValid[i][mvNum][0] = true;
        affineBMMergeCtx.mvValid[i][mvNum][1] = true;
      }
#endif
    }
    affineBMMergeCtx.interDirNeighbours[i] = 0;
    affineBMMergeCtx.affineType[i]         = AffineModel::_4_PARAMS;
    affineBMMergeCtx.mergeType[i]          = MergeType::DEFAULT_N;
    affineBMMergeCtx.bcwIdx[i]             = BCW_DEFAULT;
#if ENABLE_OBMC
    affineBMMergeCtx.obmcFlags[i] = true;
#endif
#if INTER_LIC
    affineBMMergeCtx.licFlags[i] = false;
#if JVET_AG0276_NLIC
    affineBMMergeCtx.altLMFlag[i] = false;
    affineBMMergeCtx.altLMParaNeighbours[i].resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    affineBMMergeCtx.setDefaultLICParamToCtx(i);
#endif
#endif
#if JVET_AL0160_SBSMVP
    affineBMMergeCtx.colIdx[i] = 0;
#endif
  }
#if GDR_ENABLED
  if (isEncodeGdrClean)
  {
    MergeCtx &mrgCtx = *affineBMMergeCtx.mrgCtx;
    for (int i = 0; i < MRG_MAX_NUM_CANDS; i++)
    {
      mrgCtx.mvSolid[i][0] = true;
      mrgCtx.mvSolid[i][1] = true;
      mrgCtx.mvValid[i][0] = true;
      mrgCtx.mvValid[i][1] = true;
    }
  }
#endif

  affineBMMergeCtx.numValidMergeCand = 0;
  affineBMMergeCtx.maxNumMergeCand = maxNumAffineMergeCand;

  if (slice.getSPS()->getUseAffine())
  {
    ///> Start: inherited affine candidates
#if AFFINE_MERGE_CAND_EXT
    const int CHECKED_NEI_NUM = 7;
    const PredictionUnit* npu[CHECKED_NEI_NUM];
    const PredictionUnit* npuGroup2[CHECKED_NEI_NUM];
    Position posGroup2[CHECKED_NEI_NUM];
    int numGroup2;
    numGroup2 = 0;
    int neiIdx[CHECKED_NEI_NUM];
    int aiNeibeInherited[CHECKED_NEI_NUM];
    memset(aiNeibeInherited, 0, sizeof(aiNeibeInherited));

    const Position posLB = pu.Y().bottomLeft();
    const Position posLT = pu.Y().topLeft();
    const Position posRT = pu.Y().topRight();

    Position neiPositions[CHECKED_NEI_NUM] = { posLB.offset(-2, -1), posRT.offset(-1, -2), posRT.offset(3, -2), posLB.offset(-2, 3), posLT.offset(-2, -2),
    posLT.offset(-2, 1), posLT.offset(1, -2) };

    int numAffNeighLeft = getAvailableAffineNeighboursForLeftPredictor(pu, npu, neiIdx);
    if (numAffNeighLeft > 0)
    {
      aiNeibeInherited[neiIdx[0]] = 1;
    }
    int numAffNeigh = getAvailableAffineNeighboursForAbovePredictor(pu, npu, numAffNeighLeft, neiIdx);
    if (numAffNeigh > 0)
    {
      aiNeibeInherited[neiIdx[numAffNeigh - 1]] = 1;
    }
    for (int nei = 0; nei < CHECKED_NEI_NUM; nei++)
    {
      const PredictionUnit* puNei = pu.cs->getPURestricted(neiPositions[nei], pu, pu.chType);
      if (aiNeibeInherited[nei])
      {
        continue;
      }
      if (!puNei)
      {
        continue;
      }
      if (puNei->cu->predMode != MODE_INTER)
      {
        continue;
      }
      MotionInfo mvInfo = puNei->getMotionInfo(neiPositions[nei]);
      if (!mvInfo.isInter || mvInfo.interDir <= 0 || mvInfo.interDir > 3)
      {
        continue;
      }
      posGroup2[numGroup2] = neiPositions[nei];
      npuGroup2[numGroup2++] = puNei;
    }
#else
    const PredictionUnit* npu[5];
    int numAffNeighLeft = getAvailableAffineNeighboursForLeftPredictor(pu, npu);
    int numAffNeigh = getAvailableAffineNeighboursForAbovePredictor(pu, npu, numAffNeighLeft);
#endif

    for (int idx = 0; idx < numAffNeigh; idx++)
    {
      // derive Mv from Neigh affine PU
      Mv cMv[2][3];
      const PredictionUnit* puNeigh = npu[idx];
      pu.cu->affineType = puNeigh->cu->affineType;
      if (puNeigh->interDir != 2)
      {
        xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_0, cMv[0]);
      }
      if (slice.isInterB())
      {
        if (puNeigh->interDir != 1)
        {
          xInheritedAffineMv(pu, puNeigh, REF_PIC_LIST_1, cMv[1]);
        }
      }
      if (puNeigh->interDir == 3 && isBiPredFromDifferentDirEqDistPoc(pu, puNeigh->refIdx[0], puNeigh->refIdx[1])
      && !PU::isBiRefScaled(*pu.cs, puNeigh->refIdx[0], puNeigh->refIdx[1])
      )
      {
        for (int mvNum = 0; mvNum < 3; mvNum++)
        {
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][mvNum][0].setMvField(cMv[0][mvNum], puNeigh->refIdx[0]);
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][mvNum][1].setMvField(cMv[1][mvNum], puNeigh->refIdx[1]);
        }
        affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] = puNeigh->interDir;
        affineBMMergeCtx.affineType[affineBMMergeCtx.numValidMergeCand] = puNeigh->cu->affineType;
#if ENABLE_OBMC
        affineBMMergeCtx.bcwIdx[affineBMMergeCtx.numValidMergeCand] = puNeigh->cu->bcwIdx;
#endif
#if INTER_LIC
        affineBMMergeCtx.licFlags[affineBMMergeCtx.numValidMergeCand] = puNeigh->cu->licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
        affineBMMergeCtx.loadLICParamFromPu(puNeigh, affineBMMergeCtx.numValidMergeCand, allowAltModel, puNeigh->cu->licFlag);
        affineBMMergeCtx.licInheritPara[affineBMMergeCtx.numValidMergeCand] = false;
#endif
#endif
#if ENABLE_OBMC
        affineBMMergeCtx.obmcFlags[affineBMMergeCtx.numValidMergeCand] = puNeigh->cu->obmcFlag;
#endif
#if AFFINE_MERGE_CAND_EXT
        if (!checkLastAffineMergeCandRedundancy(pu, affineBMMergeCtx))
        {
          continue;
        }
#endif
        // redundancy check
        if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
        {
          continue;
        }
        if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx)
        {
          affineBMMergeCtx.numValidMergeCand++;
          return;
        }

        // early termination
        affineBMMergeCtx.numValidMergeCand++;
        if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
      }
    }

#if AFFINE_MERGE_CAND_EXT
    MotionInfo tmvpInfo;
    tmvpInfo.interDir = 0;
    tmvpInfo.refIdx[0] = tmvpInfo.refIdx[1] = -1;
    bool       isTmvpAvailable = false;
#endif
    ///> End: inherited affine candidates

    ///> Start: Constructed affine candidates
    {
      MotionInfo mi[4];
      bool isAvailable[4] = { false };

      int8_t neighBcw[2] = { BCW_DEFAULT, BCW_DEFAULT };
      // control point: LT B2->B3->A2
      const Position posLT[3] = { pu.Y().topLeft().offset(-1, -1), pu.Y().topLeft().offset(0, -1), pu.Y().topLeft().offset(-1, 0) };
#if GDR_ENABLED
      bool miSolid[4] = { false, false, false, false };
#endif
      for (int i = 0; i < 3; i++)
      {
        const Position pos = posLT[i];
        const PredictionUnit* puNeigh = cs.getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
        if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
        {
          isAvailable[0] = true;
          mi[0] = puNeigh->getMotionInfo(pos);
          neighBcw[0] = puNeigh->cu->bcwIdx;
#if AFFINE_MERGE_CAND_EXT
          if (puNeigh->interDir != 3) neighBcw[0] = BCW_DEFAULT;
#endif
          break;
        }
      }

      // control point: RT B1->B0
      const Position posRT[2] = { pu.Y().topRight().offset(0, -1), pu.Y().topRight().offset(1, -1) };
      for (int i = 0; i < 2; i++)
      {
        const Position pos = posRT[i];
        const PredictionUnit* puNeigh = cs.getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
        if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
        {
          isAvailable[1] = true;
          mi[1] = puNeigh->getMotionInfo(pos);
          neighBcw[1] = puNeigh->cu->bcwIdx;
#if AFFINE_MERGE_CAND_EXT
          if (puNeigh->interDir != 3) neighBcw[1] = BCW_DEFAULT;
#endif
          break;
        }
      }

      // control point: LB A1->A0
      const Position posLB[2] = { pu.Y().bottomLeft().offset(-1, 0), pu.Y().bottomLeft().offset(-1, 1) };
      for (int i = 0; i < 2; i++)
      {
        const Position pos = posLB[i];
        const PredictionUnit* puNeigh = cs.getPURestricted(pos, pu, pu.chType);

#if GPM_EXTENSION
        if (puNeigh && CU::isInter(*puNeigh->cu) && puNeigh->getMotionInfo(pos).isInter && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#else
        if (puNeigh && CU::isInter(*puNeigh->cu) && PU::isDiffMER(pu.lumaPos(), pos, plevel))
#endif
        {
          isAvailable[2] = true;
          mi[2] = puNeigh->getMotionInfo(pos);
          break;
        }
      }

      // control point: RB
      if (slice.getPicHeader()->getEnableTMVPFlag())
      {
        //>> MTK colocated-RightBottom
        // offset the pos to be sure to "point" to the same position the uiAbsPartIdx would've pointed to
        Position posRB = pu.Y().bottomRight().offset(-3, -3);

        const PreCalcValues& pcv = *cs.pcv;
        Position posC0;
        bool C0Avail = false;

        bool boundaryCond = ((posRB.x + pcv.minCUWidth) < pcv.lumaWidth) && ((posRB.y + pcv.minCUHeight) < pcv.lumaHeight);
        const SubPic& curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
        if (curSubPic.getTreatedAsPicFlag())
        {
          boundaryCond = ((posRB.x + pcv.minCUWidth) <= curSubPic.getSubPicRight() &&
            (posRB.y + pcv.minCUHeight) <= curSubPic.getSubPicBottom());
        }
        if (boundaryCond)
        {
#if !JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT
          int posYInCtu = posRB.y & pcv.maxCUHeightMask;
          if (posYInCtu + 4 < pcv.maxCUHeight)
#endif
          {
            posC0 = posRB.offset(4, 4);
            C0Avail = true;
          }
        }

        Mv        cColMv;
        int       refIdx = 0;
        bool      bExistMV = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_0, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
            , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            , &refineTmvpFirstPassParams
#endif
            );
        if (bExistMV)
        {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
          {
            int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
            refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
              , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
              &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
              refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
          }
#endif
          mi[3].mv[0] = cColMv;
          mi[3].refIdx[0] = refIdx;
          mi[3].interDir = 1;
          isAvailable[3] = true;
#if AFFINE_MERGE_CAND_EXT
          tmvpInfo.mv[0] = cColMv;
          tmvpInfo.refIdx[0] = refIdx;
          tmvpInfo.interDir |= 1;
          isTmvpAvailable = true;
#endif
        }

        if (slice.isInterB())
        {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          refineTmvpFirstPassParams.refineTmvpNeedDoRefine = false;
#endif
          bExistMV = C0Avail && getColocatedMVP(pu, REF_PIC_LIST_1, posC0, cColMv, refIdx, false
#if JVET_Y0134_TMVP_REFPIC
              , true
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              , &refineTmvpFirstPassParams
#endif
              );
          if (bExistMV)
          {
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            if (refineTmvpInterPred != nullptr && refineTmvpFirstPassParams.refineTmvpNeedDoRefine)
            {
              int refineTmvpTargetRefIdx = refineTmvpFirstPassParams.refineTmvpTargetRefIdx;
              refineTmvpInterPred->refineTmvpCoverSearchForRefinedMv(false/*refineTmvpIsSbTmvp*/, pu, refineTmvpFirstPassParams.refineTmvpRefList, refineTmvpFirstPassParams.refineTmvpPos
                , cColMv, refineTmvpFirstPassParams.refineTmvpRefIdx, refineTmvpFirstPassParams.refineTmvpSbFlag, refineTmvpFirstPassParams.refineTmvpCol,
                &refineTmvpTargetRefIdx, 0/*sbTmvpType*/, refineTmvpFirstPassParams.refineTmvpColRefPicList,
                refineTmvpFirstPassParams.refineTmvpColRefPOC, *(refineTmvpFirstPassParams.refineTmvpMiPtr));
            }
#endif
            mi[3].mv[1] = cColMv;
            mi[3].refIdx[1] = refIdx;
            mi[3].interDir |= 2;
            isAvailable[3] = true;
#if AFFINE_MERGE_CAND_EXT
            tmvpInfo.mv[1] = cColMv;
            tmvpInfo.refIdx[1] = refIdx;
            tmvpInfo.interDir |= 2;
            isTmvpAvailable = true;
#endif
          }
        }
#if INTER_LIC
        mi[3].usesLIC = false;
#endif
      }

      //-------------------  insert model  -------------------//
      int order[6] = { 0, 1, 2, 3, 4, 5 };
      int modelNum = 6;
      int model[6][4] = {
        { 0, 1, 2 },          // 0:  LT, RT, LB
        { 0, 1, 3 },          // 1:  LT, RT, RB
        { 0, 2, 3 },          // 2:  LT, LB, RB
        { 1, 2, 3 },          // 3:  RT, LB, RB
        { 0, 1 },             // 4:  LT, RT
        { 0, 2 },             // 5:  LT, LB
      };

#if GDR_ENABLED
      bool modelSolid[6] =
      {
        miSolid[0] && miSolid[1] && miSolid[2],
        miSolid[0] && miSolid[1] && miSolid[3],
        miSolid[0] && miSolid[2] && miSolid[3],
        miSolid[1] && miSolid[2] && miSolid[3],
        miSolid[0] && miSolid[1],
        miSolid[0] && miSolid[2]
      };
#endif

      int verNum[6] = { 3, 3, 3, 3, 2, 2 };
      int startIdx = pu.cs->sps->getUseAffineType() ? 0 : 4;
      for (int idx = startIdx; idx < modelNum; idx++)
      {
        int modelIdx = order[idx];
#if AFFINE_MERGE_CAND_EXT
        if (getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affineBMMergeCtx
#if GDR_ENABLED
          , isEncodeGdrClean, modelSolid
#endif
        ))
        {
          if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          )
          {
            // redundancy check
            if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
            {
              continue;
            }
            if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx)
            {
              affineBMMergeCtx.numValidMergeCand++;
              return;
            }

            affineBMMergeCtx.numValidMergeCand++;
            if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
#else
        getAffineControlPointCand(pu, mi, isAvailable, model[modelIdx], ((modelIdx == 3) ? neighBcw[1] : neighBcw[0]), modelIdx, verNum[modelIdx], affMrgCtx);
        // redundancy check
        if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
        {
          continue;
        }
        if (affMrgCtx.numValidMergeCand != 0 && affMrgCtx.numValidMergeCand - 1 == mrgCandIdx)
        {
          return;
        }

        // early termination
        if (affMrgCtx.numValidMergeCand == maxNumAffineMergeCand)
        {
          return;
        }
#endif
#if AFFINE_MERGE_CAND_EXT
        if (idx == startIdx)
        {
#if JVET_Z0118_GDR
          for (int nei = 0; nei < numGroup2; nei++)
          {
            const PredictionUnit* puNei = npuGroup2[nei];
            CHECK(!npuGroup2[nei], "Invalid neighbour PU");
            MotionInfo mvInfo = puNei->getMotionInfo(posGroup2[nei]);
            if (mvInfo.isIBCmot)
            {
              continue;
            }
            if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx, (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, 0, mvInfo, posGroup2[nei], puNei->interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if INTER_LIC
              , puNei->cu->licFlag
#endif
            ))
            {
              if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[(affineBMMergeCtx.numValidMergeCand << 1) + 0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[(affineBMMergeCtx.numValidMergeCand << 1) + 1][0].refIdx))
              {
                // redundancy check
                if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
                {
                  continue;
                }
                if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
                {
                  affineBMMergeCtx.numValidMergeCand++;
                  return;
                }

                affineBMMergeCtx.numValidMergeCand++;

                // early termination
                if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
                {
                  return;
                }
              }
            }
          } //for nei
#else
          for (int nei = 0; nei < numGroup2; nei++)
          {
            const PredictionUnit* puNei = npuGroup2[nei];
            CHECK(!npuGroup2[nei], "Invalid neighbour PU");
            MotionInfo mvInfo = puNei->getMotionInfo(posGroup2[nei]);
            if (mvInfo.isIBCmot)
            {
              continue;
            }
            if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx, pu.cs->motionLut.lutAff, 0, mvInfo, posGroup2[nei], puNei->interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if INTER_LIC
              , puNei->cu->licFlag
#endif
            ))
            {
              if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
              && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
              )
              {
                // redundancy check
                if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
                {
                  continue;
                }
                if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
                {
                  affineBMMergeCtx.numValidMergeCand++;
                  return;
                }

                affineBMMergeCtx.numValidMergeCand++;

                // early termination
                if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
                {
                  return;
                }
              }
            }
          } //for nei
#endif
#if JVET_Z0118_GDR
          if (addOneInheritedHMVPAffineMergeCand(pu, affineBMMergeCtx, (isClean) ? pu.cs->motionLut.lutAffInherit1 : pu.cs->motionLut.lutAffInherit0, 0))
#else
          if (addOneInheritedHMVPAffineMergeCand(pu, affineBMMergeCtx, pu.cs->motionLut.lutAffInherit, 0))
#endif
          {
            if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
            && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
            )
            {
              // redundancy check
              if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
              {
                continue;
              }
              if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
              {
                affineBMMergeCtx.numValidMergeCand++;
                return;
              }

              affineBMMergeCtx.numValidMergeCand++;

              // early termination
              if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
              {
                return;
              }
            }
          }
        }
#endif
#if AFFINE_MERGE_CAND_EXT
        if (!((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag()))
        {
          if (idx == startIdx)
          {
            if (getBMNonAdjCstMergeCand(pu, affineBMMergeCtx))
            {
              return;
            }
          }
        }
#endif
      }

#if AFFINE_MERGE_CAND_EXT
      if ((pu.cu->slice->getPOC() - pu.cu->slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1 && pu.cu->slice->getPicHeader()->getMvdL1ZeroFlag())
      {
        if (getBMNonAdjCstMergeCand(pu, affineBMMergeCtx))
        {
          return;
        }
      }
#endif
    }
    ///> End: Constructed affine candidates
#if AFFINE_MERGE_CAND_EXT
    if (isTmvpAvailable)
    {
      Position posRB = pu.Y().bottomRight().offset(3, 3);
      if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx
#if JVET_Z0118_GDR
        , (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0
#else
        , pu.cs->motionLut.lutAff
#endif
        , 0, tmvpInfo, posRB, BCW_DEFAULT
#if INTER_LIC
        , false
#endif
      ))
      {
        if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
        && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
        )
        {
          // redundancy check
          if (!affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
          {
            if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
            {
              affineBMMergeCtx.numValidMergeCand++;
              return;
            }

            affineBMMergeCtx.numValidMergeCand++;

            // early termination
            if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
      }
    }

    for (int iAffListIdx = 1; iAffListIdx < MAX_NUM_AFF_HMVP_CANDS; iAffListIdx++)
    {
#if JVET_Z0118_GDR
      for (int nei = 0; nei < numGroup2; nei++)
      {
        const PredictionUnit* puNei = npuGroup2[nei];
        CHECK(!npuGroup2[nei], "Invalid neighbour PU");
        MotionInfo mvInfo = puNei->getMotionInfo(posGroup2[nei]);
        if (mvInfo.isIBCmot)
        {
          continue;
        }
        if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx, (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0, iAffListIdx, mvInfo, posGroup2[nei], puNei->interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if INTER_LIC
          , puNei->cu->licFlag
#endif
        ))
        {
          if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[(affineBMMergeCtx.numValidMergeCand << 1) + 0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[(affineBMMergeCtx.numValidMergeCand << 1) + 1][0].refIdx))
          {
            // redundancy check
            if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
            {
              continue;
            }
            if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
            {
              affineBMMergeCtx.numValidMergeCand++;
              return;
            }

            affineBMMergeCtx.numValidMergeCand++;

            // early termination
            if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
      } //for nei
#else
      for (int nei = 0; nei < numGroup2; nei++)
      {
        const PredictionUnit* puNei = npuGroup2[nei];
        CHECK(!npuGroup2[nei], "Invalid neighbour PU");
        MotionInfo mvInfo = puNei->getMotionInfo(posGroup2[nei]);
        if (mvInfo.isIBCmot)
        {
          continue;
        }
        if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx, pu.cs->motionLut.lutAff, iAffListIdx, mvInfo, posGroup2[nei], puNei->interDir == 3 ? puNei->cu->bcwIdx : BCW_DEFAULT
#if INTER_LIC
          , puNei->cu->licFlag
#endif
        ))
        {
          if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          )
          {
            // redundancy check
            if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
            {
              continue;
            }
            if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
            {
              affineBMMergeCtx.numValidMergeCand++;
              return;
            }

            affineBMMergeCtx.numValidMergeCand++;

            // early termination
            if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
      } //for nei
#endif

      if (isTmvpAvailable)
      {
        Position posRB = pu.Y().bottomRight().offset(3, 3);
        if (addOneAffineMergeHMVPCand(pu, affineBMMergeCtx
#if JVET_Z0118_GDR
          , (isClean) ? pu.cs->motionLut.lutAff1 : pu.cs->motionLut.lutAff0
#else
          , pu.cs->motionLut.lutAff
#endif
          , iAffListIdx, tmvpInfo, posRB, BCW_DEFAULT
#if INTER_LIC
          , false
#endif
        ))
        {
          if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
          )
          {
            // redundancy check
            if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
            {
              continue;
            }
            if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
            {
              affineBMMergeCtx.numValidMergeCand++;
              return;
            }

            affineBMMergeCtx.numValidMergeCand++;

            // early termination
            if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
            {
              return;
            }
          }
        }
      }
    }

    for (int iAffListIdx = 1; iAffListIdx < MAX_NUM_AFF_INHERIT_HMVP_CANDS; iAffListIdx++)
    {
#if JVET_Z0118_GDR
      if (addOneInheritedHMVPAffineMergeCand(pu, affineBMMergeCtx, (isClean) ? pu.cs->motionLut.lutAffInherit1 : pu.cs->motionLut.lutAffInherit0, iAffListIdx))
#else
      if (addOneInheritedHMVPAffineMergeCand(pu, affineBMMergeCtx, pu.cs->motionLut.lutAffInherit, iAffListIdx))
#endif
      {
        if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
        && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
        )
        {
          // redundancy check
          if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
          {
            continue;
          }
          if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
          {
            affineBMMergeCtx.numValidMergeCand++;
            return;
          }

          affineBMMergeCtx.numValidMergeCand++;

          // early termination
          if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
          {
            return;
          }
        }
      }
    }
    const int MAX_PAIRWISE_NUM = 9;
    const int preDefinedPairs[MAX_PAIRWISE_NUM][2] = { {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, { 2, 3}, { 0, 4}, {1, 4}, { 2, 4} };
    int iATMVPoffset = 0;
    int currSize = affineBMMergeCtx.numValidMergeCand;
    for (int pairIdx = 0; pairIdx < MAX_PAIRWISE_NUM; pairIdx++)
    {
      int idx0 = preDefinedPairs[pairIdx][0] + iATMVPoffset;
      int idx1 = preDefinedPairs[pairIdx][1] + iATMVPoffset;

      if (idx0 >= currSize || idx1 >= currSize)
      {
        break;
      }
      if ((affineBMMergeCtx.interDirNeighbours[idx0] & affineBMMergeCtx.interDirNeighbours[idx1]) == 0)
      {
        continue;
      }

      affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] = 0;

      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][1][0].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][2][0].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][1][1].setMvField(Mv(), -1);
      affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][2][1].setMvField(Mv(), -1);

      affineBMMergeCtx.bcwIdx[affineBMMergeCtx.numValidMergeCand] = BCW_DEFAULT;

#if INTER_LIC
      affineBMMergeCtx.licFlags[affineBMMergeCtx.numValidMergeCand] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      affineBMMergeCtx.setDefaultLICParamToCtx(affineBMMergeCtx.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
      affineBMMergeCtx.obmcFlags[affineBMMergeCtx.numValidMergeCand] = true;
#endif
      affineBMMergeCtx.affineType[affineBMMergeCtx.numValidMergeCand] = AffineModel::_6_PARAMS;

      int numCPMVs = 3;

      if (affineBMMergeCtx.mvFieldNeighbours[idx0][0][0].refIdx != -1 && affineBMMergeCtx.mvFieldNeighbours[idx1][0][0].refIdx == affineBMMergeCtx.mvFieldNeighbours[idx0][0][0].refIdx)
      {
        affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] |= 1;

        for (int mvIdx = 0; mvIdx < numCPMVs; mvIdx++)
        {
          Mv avgMv = affineBMMergeCtx.mvFieldNeighbours[idx0][mvIdx][0].mv;
          avgMv += affineBMMergeCtx.mvFieldNeighbours[idx1][mvIdx][0].mv;
          avgMv >>= 1;
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][mvIdx][0].setMvField(avgMv, affineBMMergeCtx.mvFieldNeighbours[idx0][0][0].refIdx);
        }
      }
      if (affineBMMergeCtx.mvFieldNeighbours[idx0][0][1].refIdx != -1 && affineBMMergeCtx.mvFieldNeighbours[idx1][0][1].refIdx == affineBMMergeCtx.mvFieldNeighbours[idx0][0][1].refIdx)
      {
        affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] |= 2;

        for (int mvIdx = 0; mvIdx < numCPMVs; mvIdx++)
        {
          Mv avgMv = affineBMMergeCtx.mvFieldNeighbours[idx0][mvIdx][1].mv;
          avgMv += affineBMMergeCtx.mvFieldNeighbours[idx1][mvIdx][1].mv;
          avgMv >>= 1;
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][mvIdx][1].setMvField(avgMv, affineBMMergeCtx.mvFieldNeighbours[idx0][0][1].refIdx);
        }
      }

      if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 0)
      {
        continue;
      }
      if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3 && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
        && !PU::isBiRefScaled(*pu.cs, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx)
      )
      {
        if (checkLastAffineMergeCandRedundancy(pu, affineBMMergeCtx))
        {
          // redundancy check
          if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
          {
            continue;
          }

          if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
          {
            affineBMMergeCtx.numValidMergeCand++;
            return;
          }

          affineBMMergeCtx.numValidMergeCand++;

          // early termination
          if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
          {
            return;
          }
        }
      }
    }
#endif
  }

  ///> zero padding
  int cnt = affineBMMergeCtx.numValidMergeCand;
#if SKIP_ZERO_PAD_CAND
  affineBMMergeCtx.numCandToTestEnc = cnt;
#endif
  while (cnt < maxNumAffineMergeCand)
  {
    for (int mvNum = 0; mvNum < 3; mvNum++)
    {
      affineBMMergeCtx.mvFieldNeighbours[cnt][mvNum][0].setMvField(Mv(0, 0), pu.cs->slice->getAffineBMDefaultRefIdx(0));
    }
    affineBMMergeCtx.interDirNeighbours[cnt] = 1;

    if (slice.isInterB())
    {
      for (int mvNum = 0; mvNum < 3; mvNum++)
      {
        affineBMMergeCtx.mvFieldNeighbours[cnt][mvNum][1].setMvField(Mv(0, 0), pu.cs->slice->getAffineBMDefaultRefIdx(1));
      }
      affineBMMergeCtx.interDirNeighbours[cnt] = 3;
    }
    affineBMMergeCtx.affineType[cnt] = AffineModel::_4_PARAMS;
    affineBMMergeCtx.interDirNeighbours[cnt] = 3;
    affineBMMergeCtx.mergeType[cnt] = MergeType::DEFAULT_N;
    affineBMMergeCtx.bcwIdx[cnt] = BCW_DEFAULT;
#if INTER_LIC
    affineBMMergeCtx.licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
    affineBMMergeCtx.setDefaultLICParamToCtx(cnt);
#endif
#endif
#if ENABLE_OBMC
    affineBMMergeCtx.obmcFlags[cnt] = true;
#endif
    if (cnt == mrgCandIdx)
    {
      affineBMMergeCtx.numValidMergeCand++;
      return;
    }
    cnt++;
    affineBMMergeCtx.numValidMergeCand++;
  }
}
bool PU::getBMNonAdjCstMergeCand(const PredictionUnit& pu, AffineMergeCtx& affineBMMergeCtx, const int mrgCandIdx)
{
  const CodingStructure& cs = *pu.cs;
  const uint32_t maxNumAffineMergeCand = AFFINE_ADAPTIVE_DMVR_INIT_SIZE;

  const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
  const Position posLT[3] = { pu.Y().topLeft().offset(-1, -1), pu.Y().topLeft().offset(0, -1), pu.Y().topLeft().offset(-1, 0) };
  const Position posRT[2] = { pu.Y().topRight().offset(0, -1), pu.Y().topRight().offset(1, -1) };
  const Position posLB[2] = { pu.Y().bottomLeft().offset(-1, 0), pu.Y().bottomLeft().offset(-1, 1) };

  for (int i = 1; i < (AFF_NON_ADJACENT_DIST + 1); i++)
  {
    MotionInfo miNew[4];
    Position   posNew[4];
    bool       isAvailableNew[4] = { false, false, false, false };
    int8_t     neighBcwNew[2] = { BCW_DEFAULT, BCW_DEFAULT };

    const Position        posTRNew = Position(posRT[0].x, posRT[0].y - (i * ((int)pu.Y().height)));
    const PredictionUnit* puNeighTRNew = cs.getPURestricted(posTRNew, pu, pu.chType);
#if GPM_EXTENSION
    if (puNeighTRNew && CU::isInter(*puNeighTRNew->cu) && puNeighTRNew->getMotionInfo(posTRNew).isInter && PU::isDiffMER(pu.lumaPos(), posTRNew, plevel))
#else
    if (puNeighTRNew && CU::isInter(*puNeighTRNew->cu) && PU::isDiffMER(pu.lumaPos(), posTRNew, plevel))
#endif
    {
      isAvailableNew[1] = true;
      miNew[1] = puNeighTRNew->getMotionInfo(posTRNew);
#if ENABLE_OBMC
      neighBcwNew[1] = puNeighTRNew->cu->bcwIdx;
#endif
      posNew[1] = posTRNew;
      CHECK(posTRNew.x < 0 || posTRNew.y < 0, "posTRNew < 0");
    }

    for (int j = 1; j < (AFF_NON_ADJACENT_DIST + 1); j++)
    {
      isAvailableNew[0] = false;
      isAvailableNew[2] = false;
      const Position        posLBNew = Position(posLB[0].x - (j * ((int)pu.Y().width)), posLB[0].y);
      const PredictionUnit* puNeighLBNew = cs.getPURestricted(posLBNew, pu, pu.chType);
#if GPM_EXTENSION
      if (puNeighLBNew && CU::isInter(*puNeighLBNew->cu) && puNeighLBNew->getMotionInfo(posLBNew).isInter && PU::isDiffMER(pu.lumaPos(), posLBNew, plevel))
#else
      if (puNeighLBNew && CU::isInter(*puNeighLBNew->cu) && PU::isDiffMER(pu.lumaPos(), posLBNew, plevel))
#endif
      {
        isAvailableNew[2] = true;
        miNew[2] = puNeighLBNew->getMotionInfo(posLBNew);
        posNew[2] = posLBNew;
        CHECK(posLBNew.x < 0 || posLBNew.y < 0, "posLBNew < 0");
      }

      PosType posX = isAvailableNew[2] ? posNew[2].x : (posLT[0].x - (j * ((int)pu.Y().width)));
      PosType posY = isAvailableNew[1] ? posNew[1].y : (posLT[0].y - (i * ((int)pu.Y().height)));
      if (posX < 0)
      {
        posX = isAvailableNew[1] ? posLT[1].x : -1;
      }
      if (posY < 0)
      {
        posY = isAvailableNew[2] ? posLT[2].y : -1;
      }

      const Position        posLTNew = Position(posX, posY);
      const PredictionUnit* puNeighLTNew = cs.getPURestricted(posLTNew, pu, pu.chType);
#if GPM_EXTENSION
      if (puNeighLTNew && CU::isInter(*puNeighLTNew->cu) && puNeighLTNew->getMotionInfo(posLTNew).isInter && PU::isDiffMER(pu.lumaPos(), posLTNew, plevel))
#else
      if (puNeighLTNew && CU::isInter(*puNeighLTNew->cu) && PU::isDiffMER(pu.lumaPos(), posLTNew, plevel))
#endif
      {
        isAvailableNew[0] = true;
        miNew[0] = puNeighLTNew->getMotionInfo(posLTNew);
#if ENABLE_OBMC
        neighBcwNew[0] = puNeighLTNew->cu->bcwIdx;
#endif
        posNew[0] = posLTNew;
        CHECK(posLTNew.x < 0 || posLTNew.y < 0, "posLTNew < 0");
      }

      if (!isAvailableNew[0] || (!isAvailableNew[1] && !isAvailableNew[2]))
      {
        continue;
      }
      int  shift = MAX_CU_DEPTH;

      int posNeiX = posNew[0].x;
      int posNeiY = posNew[0].y;
      int posCurX = pu.Y().pos().x;
      int posCurY = pu.Y().pos().y;

      int curW = pu.Y().width;
      int curH = pu.Y().height;
      int neiW = posNew[1].x - posNew[0].x;
      int neiH = posNew[2].y - posNew[0].y;
      if (!isAvailableNew[1])
      {
        neiW = pu.Y().topRight().x - posNew[0].x;
      }
      if (!isAvailableNew[2])
      {
        neiH = pu.Y().bottomLeft().y - posNew[0].y;
      }

      for (int modelIdx = 0; modelIdx < 3; modelIdx++)
      {
        if ((modelIdx == 1 && !isAvailableNew[1]) || (modelIdx == 2 && !isAvailableNew[2]))
        {
          continue;
        }
        Mv cMv[2][3];
        int8_t refIdx[2] = { -1, -1 };
        int dir = 0;
        AffineModel curType = AffineModel::_6_PARAMS;
        bool bLICFlag = false;

        for (int l = 0; l < 2; l++)
        {
          Mv mvLT, mvRT, mvLB;
          int iDMvHorX, iDMvHorY, iDMvVerX, iDMvVerY;
          int horTmp, verTmp;

          mvLT = miNew[0].mv[l];
          mvRT = miNew[1].mv[l];
          mvLB = miNew[2].mv[l];

          int iMvScaleHor = mvLT.getHor() << shift;
          int iMvScaleVer = mvLT.getVer() << shift;
          iDMvHorX = getNonAdjAffParaDivFun((mvRT - mvLT).getHor(), neiW);
          iDMvHorY = getNonAdjAffParaDivFun((mvRT - mvLT).getVer(), neiW);
          iDMvVerX = getNonAdjAffParaDivFun((mvLB - mvLT).getHor(), neiH);
          iDMvVerY = getNonAdjAffParaDivFun((mvLB - mvLT).getVer(), neiH);

          if (!modelIdx && isAvailableNew[0] && isAvailableNew[1] && isAvailableNew[2] && miNew[0].refIdx[l] >= 0
            && miNew[0].refIdx[l] == miNew[1].refIdx[l] && miNew[0].refIdx[l] == miNew[2].refIdx[l])
          {
#if INTER_LIC
            bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[1].usesLIC || miNew[2].usesLIC;
#endif
          }
          else if (modelIdx == 1 && isAvailableNew[0] && isAvailableNew[1] && miNew[0].refIdx[l] >= 0
            && miNew[0].refIdx[l] == miNew[1].refIdx[l])
          {
            iDMvVerX = -iDMvHorY;
            iDMvVerY = iDMvHorX;
#if INTER_LIC
            bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[1].usesLIC;
#endif
          }
          else if (modelIdx == 2 && isAvailableNew[0] && isAvailableNew[2] && miNew[0].refIdx[l] >= 0
            && miNew[0].refIdx[l] == miNew[2].refIdx[l])
          {
            iDMvHorX = iDMvVerY;
            iDMvHorY = -iDMvVerX;
#if INTER_LIC
            bLICFlag = bLICFlag || miNew[0].usesLIC || miNew[2].usesLIC;
#endif
          }
          else
          {
            continue;
          }

          dir |= (l + 1);
          refIdx[l] = miNew[0].refIdx[l];

          horTmp = iMvScaleHor + iDMvHorX * (posCurX - posNeiX) + iDMvVerX * (posCurY - posNeiY);
          verTmp = iMvScaleVer + iDMvHorY * (posCurX - posNeiX) + iDMvVerY * (posCurY - posNeiY);
          cMv[l][0].hor = horTmp;
          cMv[l][0].ver = verTmp;
          cMv[l][0] >>= shift;
          cMv[l][0].clipToStorageBitDepth();

          horTmp = iMvScaleHor + iDMvHorX * (posCurX + curW - posNeiX) + iDMvVerX * (posCurY - posNeiY);
          verTmp = iMvScaleVer + iDMvHorY * (posCurX + curW - posNeiX) + iDMvVerY * (posCurY - posNeiY);
          cMv[l][1].hor = horTmp;
          cMv[l][1].ver = verTmp;
          cMv[l][1] >>= shift;
          cMv[l][1].clipToStorageBitDepth();
          horTmp = iMvScaleHor + iDMvHorX * (posCurX - posNeiX) + iDMvVerX * (posCurY + curH - posNeiY);
          verTmp = iMvScaleVer + iDMvHorY * (posCurX - posNeiX) + iDMvVerY * (posCurY + curH - posNeiY);
          cMv[l][2].hor = horTmp;
          cMv[l][2].ver = verTmp;
          cMv[l][2] >>= shift;
          cMv[l][2].clipToStorageBitDepth();
        }

        if (dir != 3)
        {
          continue;
        }
        if (xCPMVSimCheck(pu, affineBMMergeCtx, cMv, dir, refIdx, curType, (dir == 3) ? neighBcwNew[0] : BCW_DEFAULT))
        {
          continue;
        }
        for (int i = 0; i < 3; i++)
        {
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][i][0].mv     = cMv[0][i];
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][i][0].refIdx = refIdx[0];
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][i][1].mv     = cMv[1][i];
          affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][i][1].refIdx = refIdx[1];
        }
        affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] = dir;
        affineBMMergeCtx.affineType[affineBMMergeCtx.numValidMergeCand] = curType;
        affineBMMergeCtx.mergeType[affineBMMergeCtx.numValidMergeCand] = MergeType::DEFAULT_N;
        affineBMMergeCtx.bcwIdx[affineBMMergeCtx.numValidMergeCand] = (dir == 3) ? neighBcwNew[0] : BCW_DEFAULT;
#if INTER_LIC
        affineBMMergeCtx.licFlags[affineBMMergeCtx.numValidMergeCand] = bLICFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
        affineBMMergeCtx.setDefaultLICParamToCtx(affineBMMergeCtx.numValidMergeCand);
#endif
#endif
#if ENABLE_OBMC
#if INTER_LIC
        affineBMMergeCtx.obmcFlags[affineBMMergeCtx.numValidMergeCand] = true;
#else
        affineBMMergeCtx.obmcFlags[affineBMMergeCtx.numValidMergeCand] = (dir != 3) ? !bLICFlag : true;
#endif
#endif
        if (affineBMMergeCtx.interDirNeighbours[affineBMMergeCtx.numValidMergeCand] == 3
            && isBiPredFromDifferentDirEqDistPoc(pu, affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][0].refIdx,
                                                     affineBMMergeCtx.mvFieldNeighbours[affineBMMergeCtx.numValidMergeCand][0][1].refIdx))
        {

          // redundancy check
          if (affineBMMergeCtx.xCheckSimilarMotion(affineBMMergeCtx.numValidMergeCand, 0))
          {
            continue;
          }

          if (affineBMMergeCtx.numValidMergeCand == mrgCandIdx) // for decoder
          {
            affineBMMergeCtx.numValidMergeCand++;
            return true;
          }

          affineBMMergeCtx.numValidMergeCand++;

          // early termination
          if (affineBMMergeCtx.numValidMergeCand == maxNumAffineMergeCand)
          {
            return true;
          }
        }
      }
    }
  }
  return false;
}
#endif


