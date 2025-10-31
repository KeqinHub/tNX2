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

/** \file     Unit.cpp
 *  \brief    defines unit as a set of blocks and basic unit types (coding, prediction, transform)
 */

#include <array>

#include "Unit.h"

#include "Buffer.h"
#include "Picture.h"
#include "ChromaFormat.h"

#include "UnitTools.h"
#include "UnitPartitioner.h"

#include "ChromaFormat.h"

 // ---------------------------------------------------------------------------
 // block method definitions
 // ---------------------------------------------------------------------------

void CompArea::xRecalcLumaToChroma()
{
  const uint32_t csx = getComponentScaleX(compID, chromaFormat);
  const uint32_t csy = getComponentScaleY(compID, chromaFormat);

  x      >>= csx;
  y      >>= csy;
  width  >>= csx;
  height >>= csy;
}

Position CompArea::chromaPos() const
{
  if (isLuma(compID))
  {
    uint32_t scaleX = getComponentScaleX(compID, chromaFormat);
    uint32_t scaleY = getComponentScaleY(compID, chromaFormat);

    return Position(x >> scaleX, y >> scaleY);
  }
  else
  {
    return *this;
  }
}

Size CompArea::lumaSize() const
{
  if( isChroma( compID ) )
  {
    uint32_t scaleX = getComponentScaleX( compID, chromaFormat );
    uint32_t scaleY = getComponentScaleY( compID, chromaFormat );

    return Size( width << scaleX, height << scaleY );
  }
  else
  {
    return *this;
  }
}

Size CompArea::chromaSize() const
{
  if( isLuma( compID ) )
  {
    uint32_t scaleX = getComponentScaleX( compID, chromaFormat );
    uint32_t scaleY = getComponentScaleY( compID, chromaFormat );

    return Size( width >> scaleX, height >> scaleY );
  }
  else
  {
    return *this;
  }
}

Position CompArea::lumaPos() const
{
  if( isChroma( compID ) )
  {
    uint32_t scaleX = getComponentScaleX( compID, chromaFormat );
    uint32_t scaleY = getComponentScaleY( compID, chromaFormat );

    return Position( x << scaleX, y << scaleY );
  }
  else
  {
    return *this;
  }
}

Position CompArea::compPos( const ComponentID compID ) const
{
  return isLuma( compID ) ? lumaPos() : chromaPos();
}

Position CompArea::chanPos( const ChannelType chType ) const
{
  return isLuma( chType ) ? lumaPos() : chromaPos();
}

// ---------------------------------------------------------------------------
// unit method definitions
// ---------------------------------------------------------------------------

UnitArea::UnitArea(const ChromaFormat _chromaFormat) : chromaFormat(_chromaFormat) { }

UnitArea::UnitArea(const ChromaFormat _chromaFormat, const Area &_area) : chromaFormat(_chromaFormat), blocks(getNumberValidComponents(_chromaFormat))
{
  const uint32_t numCh = getNumberValidComponents(chromaFormat);

  for (uint32_t i = 0; i < numCh; i++)
  {
    blocks[i] = CompArea(ComponentID(i), chromaFormat, _area, true);
  }
}

UnitArea::UnitArea(const ChromaFormat _chromaFormat, const CompArea &blkY) : chromaFormat(_chromaFormat), blocks { blkY } {}

UnitArea::UnitArea(const ChromaFormat _chromaFormat,       CompArea &&blkY) : chromaFormat(_chromaFormat), blocks { std::forward<CompArea>(blkY) } {}

UnitArea::UnitArea(const ChromaFormat _chromaFormat, const CompArea &blkY, const CompArea &blkCb, const CompArea &blkCr)  : chromaFormat(_chromaFormat), blocks { blkY, blkCb, blkCr } {}

UnitArea::UnitArea(const ChromaFormat _chromaFormat,       CompArea &&blkY,      CompArea &&blkCb,      CompArea &&blkCr) : chromaFormat(_chromaFormat), blocks { std::forward<CompArea>(blkY), std::forward<CompArea>(blkCb), std::forward<CompArea>(blkCr) } {}

bool UnitArea::contains(const UnitArea& other) const
{
  bool ret = true;
  bool any = false;

  for( const auto &blk : other.blocks )
  {
    if( blk.valid() && blocks[blk.compID].valid() )
    {
      ret &= blocks[blk.compID].contains( blk );
      any = true;
    }
  }

  return any && ret;
}

bool UnitArea::contains( const UnitArea& other, const ChannelType chType ) const
{
  bool ret = true;
  bool any = false;

  for( const auto &blk : other.blocks )
  {
    if( toChannelType( blk.compID ) == chType && blk.valid() && blocks[blk.compID].valid() )
    {
      ret &= blocks[blk.compID].contains( blk );
      any = true;
    }
  }

  return any && ret;
}

#if REUSE_CU_RESULTS_WITH_MULTIPLE_TUS || CONVERT_NUM_TU_SPLITS_TO_CFG
void UnitArea::resizeTo( const UnitArea& unitArea )
{
  for( uint32_t i = 0; i < blocks.size(); i++ )
  {
    blocks[i].resizeTo( unitArea.blocks[i] );
  }
}
#endif

void UnitArea::repositionTo(const UnitArea& unitArea)
{
  for(uint32_t i = 0; i < blocks.size(); i++)
  {
    blocks[i].repositionTo(unitArea.blocks[i]);
  }
}

UnitArea UnitArea::singleChan(const ChannelType chType) const
{
  UnitArea ret(chromaFormat);

  for (const auto &blk : blocks)
  {
    ret.blocks.push_back(toChannelType(blk.compID) == chType ? blk : CompArea());
  }

  return ret;
}

// ---------------------------------------------------------------------------
// coding unit method definitions
// ---------------------------------------------------------------------------

CodingUnit::CodingUnit(const UnitArea &unit)
  : UnitArea(unit)
  , cs(nullptr)
  , slice(nullptr)
  , chType(ChannelType::LUMA)
  , next(nullptr)
  , firstPU(nullptr)
  , lastPU(nullptr)
  , firstTU(nullptr)
  , lastTU(nullptr)
{
  initData();
}
CodingUnit::CodingUnit(const ChromaFormat _chromaFormat, const Area &_area)
  : UnitArea(_chromaFormat, _area)
  , cs(nullptr)
  , slice(nullptr)
  , chType(ChannelType::LUMA)
  , next(nullptr)
  , firstPU(nullptr)
  , lastPU(nullptr)
  , firstTU(nullptr)
  , lastTU(nullptr)
{
  initData();
}

CodingUnit& CodingUnit::operator=( const CodingUnit& other )
{
  slice             = other.slice;
  predMode          = other.predMode;
  qtDepth           = other.qtDepth;
  depth             = other.depth;
  btDepth           = other.btDepth;
  mtDepth           = other.mtDepth;
#if JVET_AH0135_TEMPORAL_PARTITIONING
  mtImplicitDepth   = other.mtImplicitDepth;
#endif
  splitSeries       = other.splitSeries;
  skip              = other.skip;
  mmvdSkip = other.mmvdSkip;
  affine            = other.affine;
  affineType        = other.affineType;
  colorTransform = other.colorTransform;
  geoFlag           = other.geoFlag;
  bdpcmMode         = other.bdpcmMode;
  bdpcmModeChroma   = other.bdpcmModeChroma;
  qp                = other.qp;
  chromaQpAdj       = other.chromaQpAdj;
  rootCbf           = other.rootCbf;
  sbtInfo           = other.sbtInfo;
  mtsFlag           = other.mtsFlag;
  lfnstIdx          = other.lfnstIdx;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  indicesRepresentationPnn = other.indicesRepresentationPnn;
  lfnstSecFlag = other.lfnstSecFlag;
#endif
#if JVET_AG0146_DIMD_ITMP_IBC
  isBvDimd = other.isBvDimd;
  bvDimd = other.bvDimd;
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  lfnstFlag         = other.lfnstFlag;
#if JVET_AI0050_INTER_MTSS
  lfnstIntra        = other.lfnstIntra;
#endif
#endif
  tileIdx           = other.tileIdx;
  imv               = other.imv;
  bcwIdx            = other.bcwIdx;
#if JVET_AC0112_IBC_LIC
  ibcLicFlag = other.ibcLicFlag;
#endif
#if JVET_AA0070_RRIBC
  rribcFlipType = other.rribcFlipType;
#endif
#if TMRL
  tmrlFlag = other.tmrlFlag;
  tmrlListIdx = other.tmrlListIdx;
#endif
  for (int i = 0; i<2; i++)
  {
    refIdxBi[i] = other.refIdxBi[i];
  }

  smvdMode        = other.smvdMode;
  mipFlag           = other.mipFlag;
#if JVET_AC0105_DIRECTIONAL_PLANAR
  plIdx             = other.plIdx;
#endif
#if DIMD
  dimdFlag          = other.dimdFlag;
  dimdInfo.dimdIsBlend = other.dimdInfo.dimdIsBlend;
  for (int i = 0; i < DIMD_FUSION_NUM; i++)
  {
    dimdInfo.dimdModes[i] = other.dimdInfo.dimdModes[i];
    dimdInfo.dimdFusionWeight[i] = other.dimdInfo.dimdFusionWeight[i];
  }

  dimdChromaMode = other.dimdChromaMode;
#if JVET_AH0136_CHROMA_REORDERING
  for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
  {
    dimdChromaModes[i] = other.dimdChromaModes[i];
  }
#endif

  obicFlag = other.obicFlag;
  obicInfo.obicIsBlend = other.obicInfo.obicIsBlend;
  for (int i = 0; i < OBIC_FUSION_NUM; i++)
  {
    obicInfo.obicModes[i] = other.obicInfo.obicModes[i];
    obicInfo.obicFusionWeight[i] = other.obicInfo.obicFusionWeight[i];
  }
#endif

#if MIP_DIMD_LFNST
  mipDimdMode = other.mipDimdMode;
#endif
#if JVET_AK0064_CCP_LFNST_NSPT
  for (int i = 0; i < 4; i++)
  {
    ccpChromaDimdMode[i] = other.ccpChromaDimdMode[i];
  }
#endif

#if JVET_AK0059_MDIP
  mdipFlag       = other.mdipFlag;
  mdipMode       = other.mdipMode;
  isModeExcluded = other.isModeExcluded;
  std::memcpy(excludingMode, other.excludingMode, sizeof(excludingMode));
#endif
#if TIMD
  timdFlag     = other.timdFlag;
  timdInfo = other.timdInfo;
  timdMrg     = other.timdMrg;
  timdMrgCand = other.timdMrgCand;
  for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
  {
    timdMrgList[i] = other.timdMrgList[i];
  }
#endif

#if SGPM
  sgpmFlag     = other.sgpmFlag;
  sgpmIdx      = other.sgpmIdx;
#if RSGPM || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  sgpmDimdMode = other.sgpmDimdMode;
#endif
  for (int i = 0; i < SGPM_NUM; i++)
  {
    sgpmList[i] = other.sgpmList[i];
  }
#endif

#if EIP
  eipFlag = other.eipFlag;
  eipMerge = other.eipMerge;
  eipModel = other.eipModel;
  eipMmFlag = other.eipMmFlag;
#endif

#if INTRA_TMP
  tmpFlag          = other.tmpFlag;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
  intraTmpDimdMode = other.intraTmpDimdMode;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP 
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  tmpXdisp = other.tmpXdisp;
  tmpYdisp = other.tmpYdisp;
#endif
  tmpIdx        = other.tmpIdx;
  tmpFusionFlag = other.tmpFusionFlag;
  tmpFlmFlag    = other.tmpFlmFlag;
#if JVET_AG0136_INTRA_TMP_LIC
  tmpLicFlag    = other.tmpLicFlag;
#endif
  tmpIsSubPel  = other.tmpIsSubPel;
  tmpSubPelIdx = other.tmpSubPelIdx;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  tmpFracIdx = other.tmpFracIdx;
#endif
#else
  tmpXdisp = other.tmpXdisp;
  tmpYdisp = other.tmpYdisp;
  tmpNumCand = other.tmpNumCand;
#endif
#endif

#if JVET_AH0136_CHROMA_REORDERING
  for (uint32_t i = 0; i < NUM_NONLM_CHROMA_MODE; i++)
  {
    chromaList[i] = other.chromaList[i];
  }
#endif

#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION 
  candModeListForTransform = other.candModeListForTransform;
#endif
#if JVET_AK0217_INTRA_MTSS
  candModeListForTransformMtss = other.candModeListForTransformMtss;
  candCostListForTransformMtss = other.candCostListForTransformMtss;
#endif

#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AG0061_INTER_LFNST_NSPT
  dimdDerivedIntraDir = other.dimdDerivedIntraDir;
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AI0050_INTER_MTSS
  dimdDerivedIntraDir2nd = other.dimdDerivedIntraDir2nd;
#endif
#if ENABLE_OBMC
  obmcFlag          = other.obmcFlag;
  isobmcMC          = other.isobmcMC;
#endif
#if INTER_LIC
  licFlag           = other.licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  licInheritPara = other.licInheritPara;
#endif
#if JVET_AG0276_NLIC
  altLMFlag = other.altLMFlag;
  altLMParaUnit = other.altLMParaUnit;
#if INTER_LIC
  altLMBRParaUnit = other.altLMBRParaUnit;
#endif
#if ENABLE_OBMC
  secAltLMParaUnit = other.secAltLMParaUnit;
#endif
#endif
#endif
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  for (int i = 0; i < 2; i++)
  {
    for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
    {
      licScale[i][comp] = other.licScale[i][comp];
      licOffset[i][comp] = other.licOffset[i][comp];
    }
  }
#endif
  if (slice->getSPS()->getPLTMode())
  {
    for (int idx = 0; idx < MAX_NUM_CHANNEL_TYPE; idx++)
    {
      curPLTSize[idx]   = other.curPLTSize[idx];
      useEscape[idx]    = other.useEscape[idx];
      useRotation[idx]  = other.useRotation[idx];
      reusePLTSize[idx] = other.reusePLTSize[idx];
      lastPLTSize[idx]  = other.lastPLTSize[idx];
      std::copy_n(other.reuseflag[idx], MAXPLTPREDSIZE, reuseflag[idx]);
    }

    for (int idx = 0; idx < MAX_NUM_COMPONENT; idx++)
    {
      std::copy_n(other.curPLT[idx], MAXPLTSIZE, curPLT[idx]);
    }
  }

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  treeType          = other.treeType;
  modeType          = other.modeType;
  modeTypeSeries    = other.modeTypeSeries;
#endif
  return *this;
}

void CodingUnit::initData()
{
  predMode          = NUMBER_OF_PREDICTION_MODES;
  qtDepth           = 0;
  depth             = 0;
  btDepth           = 0;
  mtDepth           = 0;
#if JVET_AH0135_TEMPORAL_PARTITIONING
  mtImplicitDepth   = 0;
#endif
  splitSeries       = 0;
  skip              = false;
  mmvdSkip = false;
  affine            = false;
  affineType        = AffineModel::_4_PARAMS;
  colorTransform = false;
  geoFlag           = false;
  bdpcmMode         = BdpcmMode::NONE;
  bdpcmModeChroma   = BdpcmMode::NONE;
  qp                = 0;
  chromaQpAdj       = 0;
  rootCbf           = true;
  sbtInfo           = 0;
  mtsFlag           = 0;
#if JVET_AG0061_INTER_LFNST_NSPT
  lfnstFlag         = 0;
#if JVET_AI0050_INTER_MTSS
  lfnstIntra        = 0;
#endif
#endif
#if JVET_AG0146_DIMD_ITMP_IBC
  isBvDimd  = 0;
  bvDimd    = Mv(0, 0);
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AG0061_INTER_LFNST_NSPT
  dimdDerivedIntraDir = PLANAR_IDX;
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AI0050_INTER_MTSS
  dimdDerivedIntraDir2nd = PLANAR_IDX;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  candModeListForTransform.resize(2);
  candModeListForTransform[0] = 0;
  candModeListForTransform[1] = 0;
#endif
  lfnstIdx          = 0;
  tileIdx           = 0;
  imv               = 0;
  bcwIdx            = BCW_DEFAULT;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  for (auto it{indicesRepresentationPnn.begin()}; it != indicesRepresentationPnn.end(); it++)
  {
    std::fill(it->begin(), it->end(), MAX_INT);
  }
  lfnstSecFlag = false;
#endif
#if JVET_AC0112_IBC_LIC
  ibcLicFlag = false;
#endif
#if JVET_AA0070_RRIBC
  rribcFlipType = 0;
#endif
#if TMRL
  tmrlFlag = false;
  tmrlListIdx = 0;
#endif
  for (int i = 0; i < 2; i++)
  {
    refIdxBi[i] = -1;
  }
  smvdMode        = 0;
  mipFlag           = false;
#if INTRA_TMP
  tmpFlag = false;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
  intraTmpDimdMode = -1;
#endif

#if JVET_AD0086_ENHANCED_INTRA_TMP
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  tmpXdisp = 0;
  tmpYdisp = 0;
#endif
  tmpIdx        = 0;
  tmpFusionFlag = false;
  tmpFlmFlag    = false;
  tmpIsSubPel  = 0;
  tmpSubPelIdx = -1;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  tmpFracIdx = -1;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  tmpLicFlag   = false;
#endif
#else
  tmpNumCand = 0;
  tmpXdisp = 0;
  tmpYdisp = 0;
#endif
#endif
#if JVET_AH0136_CHROMA_REORDERING
  for (uint32_t i = 0; i < NUM_NONLM_CHROMA_MODE; i++)
  {
    chromaList[i] = -1;
  }
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
  plIdx             = PlanarMode::PLANAR;
#endif
#if DIMD
  dimdFlag = false;
  dimdInfo.dimdIsBlend = false;
  for (int i = 0; i < DIMD_FUSION_NUM; i++)
  {
    dimdInfo.dimdModes[i] = -1;
    dimdInfo.dimdFusionWeight[i] = 0;
  }

  dimdChromaMode = -1;
#if JVET_AH0136_CHROMA_REORDERING
  for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
  {
    dimdChromaModes[i] = -1;
  }
#endif
  obicFlag = false;
  obicInfo.obicIsBlend = false;
  for (int i = 0; i < OBIC_FUSION_NUM; i++)
  {
    obicInfo.obicModes[i] = -1;
    obicInfo.obicFusionWeight[i] = 0;
  }
#endif

#if MIP_DIMD_LFNST
  mipDimdMode = 0;
#endif
#if JVET_AK0064_CCP_LFNST_NSPT
  for (int i = 0; i < 4; i++)
  {
    ccpChromaDimdMode[i] = PLANAR_IDX;
  }
#endif

#if JVET_AK0059_MDIP
  mdipFlag       = false;
  mdipMode       = -1;
  isModeExcluded = true;
  for (int i=0; i < EXCLUDING_MODE_NUM; i++)
  {
    excludingMode[i] = -1;
  }
#endif
#if TIMD
  timdFlag     = false;
  timdInfo = TimdInfo();
  timdMrg     = 0;
  timdMrgCand = -1;
  for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
  {
    timdMrgList[i] = TimdInfo();
  }
#endif
#if SGPM
  sgpmFlag     = false;
  sgpmIdx      = 0;
#if RSGPM || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  sgpmDimdMode = 0;
#endif
  for (int i = 0; i < SGPM_NUM; i++)
  {
    sgpmList[i] = SgpmInfo();
  }
#endif
#if EIP
  eipFlag = false;
  eipMerge = false;
  eipMmFlag = false;
#endif
#if INTER_LIC
  licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  licInheritPara = false;
#endif
#if JVET_AG0276_NLIC
  altLMFlag = false;
  altLMParaUnit.resetAltLinearModel();
  altLMBRParaUnit.resetAltLinearModel();
#if ENABLE_OBMC
  secAltLMParaUnit.resetAltLinearModel();
#endif
#endif
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
  for (int i = 0; i < 2; i++)
  {
    for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
    {
      licScale[i][comp] = LIC_BASE_SCALE;
      licOffset[i][comp] = 0;
    }
  }
#endif
  if (cs && cs->sps->getPLTMode())
  {
    for (int idx = 0; idx < MAX_NUM_CHANNEL_TYPE; idx++)
    {
      curPLTSize[idx]   = 0;
      reusePLTSize[idx] = 0;
      lastPLTSize[idx]  = 0;
      useEscape[idx]    = false;
      useRotation[idx]  = false;
      std::fill_n(reuseflag[idx], MAXPLTPREDSIZE, false);
    }

    for (int idx = 0; idx < MAX_NUM_COMPONENT; idx++)
    {
      std::fill_n(curPLT[idx], MAXPLTSIZE, 0);
    }
  }
#if ENABLE_OBMC
  obmcFlag          = true;
  isobmcMC          = false;
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  treeType          = TREE_D;
  modeType          = MODE_TYPE_ALL;
  modeTypeSeries    = 0;
#endif
}

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
const bool CodingUnit::isSepTree() const
{
  return treeType != TREE_D || CS::isDualITree( *cs );
}

const bool CodingUnit::isLocalSepTree() const
{
  return treeType != TREE_D && !CS::isDualITree(*cs);
}
#endif

#if !CCLM_LATENCY_RESTRICTION_RMV
const bool CodingUnit::checkCCLMAllowed() const
{
  bool allowCCLM = false;

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( isLuma( chType ) ) //single tree I slice or non-I slice
#else
  if( !CS::isDualITree( *cs ) ) //single tree I slice or non-I slice (Note: judging chType is no longer equivalent to checking dual-tree I slice since the local dual-tree is introduced)
#endif
  {
    allowCCLM = true;
  }
  else if( slice->getSPS()->getCTUSize() <= 32 ) //dual tree, CTUsize < 64
  {
    allowCCLM = true;
  }
  else //dual tree, CTU size 64 or 128
  {
#if TU_256
    int depthFor64x64Node = 0;
#else
    int depthFor64x64Node = slice->getSPS()->getCTUSize() == 128 ? 1 : 0;
#endif
    const PartSplit cuSplitTypeDepth1 = CU::getSplitAtDepth( *this, depthFor64x64Node );
    const PartSplit cuSplitTypeDepth2 = CU::getSplitAtDepth( *this, depthFor64x64Node + 1 );

    //allow CCLM if 64x64 chroma tree node uses QT split or HBT+VBT split combination
    if( cuSplitTypeDepth1 == CU_QUAD_SPLIT || (cuSplitTypeDepth1 == CU_HORZ_SPLIT && cuSplitTypeDepth2 == CU_VERT_SPLIT) )
    {
      if (chromaFormat == ChromaFormat::_420)
      {
#if TU_256
        CHECK( !(blocks[COMPONENT_Cb].width <= 32 && blocks[COMPONENT_Cb].height <= 32), "chroma cu size shall be <= 32x32 for YUV420 format" );
#else
        CHECK( !(blocks[COMPONENT_Cb].width <= 16 && blocks[COMPONENT_Cb].height <= 16), "chroma cu size shall be <= 16x16 for YUV420 format" );
#endif
      }
      allowCCLM = true;
    }
    //allow CCLM if 64x64 chroma tree node uses NS (No Split) and becomes a chroma CU containing 32x32 chroma blocks
    else if( cuSplitTypeDepth1 == CU_DONT_SPLIT )
    {
      if (chromaFormat == ChromaFormat::_420)
      {
#if TU_256
        CHECK( !(blocks[COMPONENT_Cb].width >= 32 && blocks[COMPONENT_Cb].height >= 32), "chroma cu size shall be 64x64 for YUV420 format" );
#else
        CHECK( !(blocks[COMPONENT_Cb].width == 32 && blocks[COMPONENT_Cb].height == 32), "chroma cu size shall be 32x32 for YUV420 format" );
#endif
      }
      allowCCLM = true;
    }
    //allow CCLM if 64x32 chroma tree node uses NS and becomes a chroma CU containing 32x16 chroma blocks
    else if( cuSplitTypeDepth1 == CU_HORZ_SPLIT && cuSplitTypeDepth2 == CU_DONT_SPLIT )
    {
      if (chromaFormat == ChromaFormat::_420)
      {
#if TU_256
        CHECK( !(blocks[COMPONENT_Cb].width >= 32 && blocks[COMPONENT_Cb].height >= 16), "chroma cu size shall be 32x16 for YUV420 format" );
#else
        CHECK( !(blocks[COMPONENT_Cb].width == 32 && blocks[COMPONENT_Cb].height == 16), "chroma cu size shall be 32x16 for YUV420 format" );
#endif
      }
      allowCCLM = true;
    }

    //further check luma conditions
    if( allowCCLM )
    {
      //disallow CCLM if luma 64x64 block uses BT or TT or NS with ISP
      const Position lumaRefPos( chromaPos().x << getComponentScaleX( COMPONENT_Cb, chromaFormat ), chromaPos().y << getComponentScaleY( COMPONENT_Cb, chromaFormat ) );
      const CodingUnit *colLumaCu = cs->picture->cs->getCU(lumaRefPos, ChannelType::LUMA);

#if TU_256
      if( colLumaCu->lwidth() < MAX_TB_SIZEY || colLumaCu->lheight() < MAX_TB_SIZEY ) //further split at 64x64 luma node
#else
      if( colLumaCu->lwidth() < 64 || colLumaCu->lheight() < 64 ) //further split at 64x64 luma node
#endif
      {
        const PartSplit cuSplitTypeDepth1Luma = CU::getSplitAtDepth( *colLumaCu, depthFor64x64Node );
        CHECK( !(cuSplitTypeDepth1Luma >= CU_QUAD_SPLIT && cuSplitTypeDepth1Luma <= CU_TRIV_SPLIT), "split mode shall be BT, TT or QT" );
        if( cuSplitTypeDepth1Luma != CU_QUAD_SPLIT )
        {
          allowCCLM = false;
        }
      }
    }
  }

  return allowCCLM;
}
#endif

const uint8_t CodingUnit::checkAllowedSbt() const
{
  if( !slice->getSPS()->getUseSbt() )
  {
    return 0;
  }

  //check on prediction mode
  if (predMode == MODE_INTRA || predMode == MODE_IBC || predMode == MODE_PLT ) //intra, palette or IBC
  {
    return 0;
  }
  if( firstPU->ciipFlag )
  {
    return 0;
  }

  const int cuWidth  = lwidth();
  const int cuHeight = lheight();

  //parameter
  const int maxSbtCUSize = cs->sps->getMaxTbSize();
  const int minSbtCUSize = 1 << (MIN_CU_LOG2 + 1);

  //check on size
  if( cuWidth > maxSbtCUSize || cuHeight > maxSbtCUSize )
  {
    return 0;
  }

  std::array<bool, NUMBER_SBT_IDX> allowType;

  allowType.fill(false);
  allowType[SBT_VER_HALF] = cuWidth >= minSbtCUSize;
  allowType[SBT_HOR_HALF] = cuHeight >= minSbtCUSize;
  allowType[SBT_VER_QUAD] = cuWidth >= 2 * minSbtCUSize;
  allowType[SBT_HOR_QUAD] = cuHeight >= 2 * minSbtCUSize;
#if JVET_AJ0260_SBT_CORNER_MODE
  allowType[ SBT_QUAD ] = cuWidth >= minSbtCUSize && cuHeight >= minSbtCUSize && cuWidth >= SBT_QUAD_MIN_BLOCK_SIZE && cuHeight >= SBT_QUAD_MIN_BLOCK_SIZE;
  allowType[ SBT_QUARTER ] = cuWidth >= minSbtCUSize && cuHeight >= minSbtCUSize && cuWidth >= SBT_QUARTER_MIN_BLOCK_SIZE && cuHeight >= SBT_QUARTER_MIN_BLOCK_SIZE;
#endif

  uint8_t sbtAllowed = 0;

  for (int i = 0; i < allowType.size(); i++)
  {
    sbtAllowed += (uint8_t) allowType[i] << i;
  }

  return sbtAllowed;
}

uint8_t CodingUnit::getSbtTuSplit() const
{
  uint8_t sbtTuSplitType = 0;

  switch( getSbtIdx() )
  {
  case SBT_VER_HALF: sbtTuSplitType = ( getSbtPos() == SBT_POS0 ? 0 : 1 ) + SBT_VER_HALF_POS0_SPLIT; break;
  case SBT_HOR_HALF: sbtTuSplitType = ( getSbtPos() == SBT_POS0 ? 0 : 1 ) + SBT_HOR_HALF_POS0_SPLIT; break;
  case SBT_VER_QUAD: sbtTuSplitType = ( getSbtPos() == SBT_POS0 ? 0 : 1 ) + SBT_VER_QUAD_POS0_SPLIT; break;
  case SBT_HOR_QUAD: sbtTuSplitType = ( getSbtPos() == SBT_POS0 ? 0 : 1 ) + SBT_HOR_QUAD_POS0_SPLIT; break;
#if JVET_AJ0260_SBT_CORNER_MODE
  case SBT_QUAD:     sbtTuSplitType = getSbtPos() + SBT_QUAD_POSTL_SPLIT;    break;
  case SBT_QUARTER:  sbtTuSplitType = getSbtPos() + SBT_QUARTER_POSTL_SPLIT; break;
#endif
  default: assert( 0 );  break;
  }

#if JVET_AJ0260_SBT_CORNER_MODE
  CHECKD( sbtTuSplitType < SBT_VER_HALF_POS0_SPLIT || sbtTuSplitType >= NUM_PART_SPLIT, "Wrong SBT split type" );
#else
  CHECKD( sbtTuSplitType < SBT_VER_HALF_POS0_SPLIT || sbtTuSplitType > SBT_HOR_QUAD_POS1_SPLIT, "Wrong SBT split type" );
#endif
  return sbtTuSplitType;
}

#if JVET_AJ0260_SBT_CORNER_MODE
const int CodingUnit::getSbtTuIdx() const
{
  int idx = 0;

  if( sbtInfo )
  {
    const int sbtIdx = getSbtIdx();
    const int sbtPos = getSbtPos();

    if( sbtIdx == SBT_QUAD )
    {
      idx = sbtPos;
    }
    else if( sbtIdx == SBT_QUARTER )
    {
      if( sbtPos == 0 )
      {
        idx = 0;
      }
      else if( sbtPos == 1 )
      {
        idx = 3;
      }
      else if( sbtPos == 2 )
      {
        idx = 12;
      }
      else if( sbtPos == 3 )
      {
        idx = 15;
      }
      else
      {
        CHECK( true, "Wrong SBT position" );
      }
    }
    else
    {
      idx = sbtPos;
    }
  }

  return idx;
}
#endif

// ---------------------------------------------------------------------------
// prediction unit method definitions
// ---------------------------------------------------------------------------

PredictionUnit::PredictionUnit(const UnitArea &unit)
  : UnitArea(unit), cu(nullptr), cs(nullptr), chType(ChannelType::LUMA), next(nullptr)
{
  initData();
}
PredictionUnit::PredictionUnit(const ChromaFormat _chromaFormat, const Area &_area)
  : UnitArea(_chromaFormat, _area), cu(nullptr), cs(nullptr), chType(ChannelType::LUMA), next(nullptr)
{
  initData();
}

void PredictionUnit::initData()
{
  intraDir[ChannelType::LUMA]   = DC_IDX;
  intraDir[ChannelType::CHROMA] = PLANAR_IDX;
#if SGPM
  intraDir1[ChannelType::LUMA]   = DC_IDX;
  intraDir1[ChannelType::CHROMA] = PLANAR_IDX;
#endif
  mipTransposedFlag = false;
  multiRefIdx = 0;
#if DIMD
  isChromaFusion = false;
#endif
  parseLumaMode = false;
  candId = -1;
  parseChromaMode = false;
  mpmFlag = false;
  intraPredIdx = -1;
#if SECONDARY_MPM
  secondMpmFlag = false;
#endif
#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  cccmFlag    = 0;
  cccmNoSubFlag = 0;
  cccmMultiFilterIdx = 0;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  decoderDerivedCcpMode = 0;
  decoderDerivedNonLocalCCPFusion = 0;
#endif
#if JVET_Z0050_CCLM_SLOPE
  cclmOffsets = {};
#endif
#if JVET_AA0126_GLM
  glmIdc = 0;
#endif
#if TMRL_CHROMA
  chromaMrlIdx = 0;
  chromaTmrlFlag = false;
  chromaTmrlIdx = 0;
#endif
#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  idxIntraCcpMerge           = 0;
  curCand = {};
  curCand.type = CCP_TYPE_NONE;
#endif
#if JVET_AD0120_LBCCP
  lbccpFlag = 0;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  ccpMergeAdjustFlag = 0;
#endif

  // inter data
#if JVET_AL0160_SBSMVP
  colIdx = 0;
#endif
  mergeFlag   = false;
  regularMergeFlag = false;
#if INTER_LIC
  mergeOppositeLic = false;
  affineOppositeLic = false;
#endif
  mergeIdx    = MAX_UCHAR;
  geoSplitDir  = MAX_UCHAR;
  geoMergeIdx.fill(MAX_UCHAR);
#if GPM_EXTENSION
  gpmIntraFlag = false;

  for (uint8_t part = 0; part < 2; part++)
  {
    gpmAffFlag[part] = false;
    gpmPartAffType[part] = AffineModel::NUM;
    gpmPartRefIdx[part][0] = -1;
    gpmPartRefIdx[part][1] = -1;

    for (uint8_t cp = 0; cp < AFFINE_MAX_NUM_CP; cp++)
    {
      gpmPartmvAffi[part][0][cp].setZero();
      gpmPartmvAffi[part][1][cp].setZero();
    }
  }

  geoMMVDFlag[0] = false;
  geoMMVDIdx[0]  = MAX_UCHAR;
  geoMMVDFlag[1] = false;
  geoMMVDIdx[1]  = MAX_UCHAR;

  geoBldIdx = MAX_UCHAR;
  gpmDirMode = 0;
  gpmDmvrRefine[0] = false;
  gpmDmvrRefine[1] = false;
#endif
#if ADAPT_DMVR
  bmMergeFlag = false;
  bmDir = 0;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  affBMMergeFlag = false;
  affBMDir = 0;
#endif
  mmvdMergeFlag = false;
  mmvdMergeIdx.val = MmvdIdx::INVALID;
#if JVET_AA0061_IBC_MBVD
  ibcMbvdMergeFlag = false;
  ibcMbvdMergeIdx = MAX_INT;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  ibcMergeIdx1 = MAX_INT;
#endif
#if AFFINE_MMVD
  afMmvdFlag = false;
  afMmvdBaseIdx = UINT8_MAX;
  afMmvdStep = UINT8_MAX;
  afMmvdDir = UINT8_MAX;
#endif
  interDir    = MAX_UCHAR;
  mergeType        = MergeType::DEFAULT_N;
  bv.setZero();
  bvd.setZero();
#if JVET_AC0112_IBC_CIIP
  ibcCiipFlag = false;
  ibcCiipIntraIdx = 0;
#endif
#if JVET_AC0112_IBC_GPM
  ibcGpmFlag = false;
  ibcGpmSplitDir = MAX_UCHAR;
  ibcGpmMergeIdx0 = MAX_UCHAR;
  ibcGpmMergeIdx1 = MAX_UCHAR;
  ibcGpmBldIdx = MAX_UCHAR;
#endif
#if MULTI_PASS_DMVR
  bdmvrRefine = false;
#else
  for (uint32_t i = 0; i < MAX_NUM_SUBCU_DMVR; i++)
  {
    mvdL0SubPu[i].setZero();
  }
#endif
#if MULTI_PASS_DMVR_EXTENSION
  availableBdofRefinedMv = 0;
#endif
  dmvrImpreciseMv = false;
  for (uint32_t i = 0; i < NUM_REF_PIC_LIST_01; i++)
  {
#if AMVP_MERGE_MODE || JVET_AE0169_BIPREDICTIVE_IBC
    amvpMergeModeFlag[i] = false;
#endif
    mvpIdx[i] = MAX_UCHAR;
    mvpNum[i] = MAX_UCHAR;
    refIdx[i] = -1;
    mv[i]     .setZero();
    mvd[i]    .setZero();
#if JVET_AC0104_IBC_BVD_PREDICTION
    mvsdIdx[i] = -1;
#endif
#if MULTI_HYP_PRED && JVET_AG0276_NLIC && INTER_LIC
    orgMv4AltLM[i].setZero();
#endif
    for( uint32_t j = 0; j < 3; j++ )
    {
      mvdAffi[i][j].setZero();
    }
    for ( uint32_t j = 0; j < 3; j++ )
    {
      mvAffi[i][j].setZero();
#if GDR_ENABLED
      mvAffiSolid[i][j] = true;
      mvAffiValid[i][j] = true;
#endif
    }
  }
  ciipFlag = false;
#if JVET_AG0135_AFFINE_CIIP
  ciipAffine = false;
#endif
#if CIIP_EXTENSION
  ciipPDPC = false;
#endif
  mmvdEncOptMode = 0;
#if MULTI_HYP_PRED
  addHypData.clear();
  numAddHyps = 0;
  numSignalledHyps = 0;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  amvpSbTmvpFlag = false;
  amvpSbTmvpMvdIdx = -1;
#endif
}

PredictionUnit& PredictionUnit::operator=( const MotionInfo& mi )
{
  interDir = mi.interDir;

  for( uint32_t i = 0; i < NUM_REF_PIC_LIST_01; i++ )
  {
    refIdx[i] = mi.refIdx[i];
    mv    [i] = mi.mv[i];
  }
#if MULTI_HYP_PRED
  addHypData.clear();
  numAddHyps = 0;
  numSignalledHyps = 0;
#endif
  return *this;
}

const MotionInfo& PredictionUnit::getMotionInfo() const
{
  return cs->getMotionInfo( lumaPos() );
}

const MotionInfo& PredictionUnit::getMotionInfo( const Position& pos ) const
{
  CHECKD( !Y().contains( pos ), "Trying to access motion info outsied of PU" );
  return cs->getMotionInfo( pos );
}

MotionBuf PredictionUnit::getMotionBuf()
{
  return cs->getMotionBuf( *this );
}

CMotionBuf PredictionUnit::getMotionBuf() const
{
  return cs->getMotionBuf( *this );
}


#if JVET_AC0104_IBC_BVD_PREDICTION
bool PredictionUnit::isBvdPredApplicable() const
{
  return cs->sps->getUseBvdPred()
    ;
}
#endif

#if JVET_AA0070_RRIBC
uint32_t PredictionUnit::getBvType() const
{
#if JVET_AA0070_RRIBC
  int bvType = cu->rribcFlipType;
#else
  int bvType = 0;
#endif

  // 0: 2-D; 1: Hor 1-D; 2: Ver 1-D
  return bvType;
}
#endif

bool PredictionUnit::checkUseInterLayerRef() const
{
  bool useInterLayerRef=false;
  for( uint32_t i = 0; i < NUM_REF_PIC_LIST_01; i++ )
  {
    if (refIdx[i] >= 0)
    {
      useInterLayerRef |= cu->slice->getRpl(RefPicList(i))->isInterLayerRefPic(refIdx[i]);
    }
  }
  return useInterLayerRef;
}
#if AFFINE_MERGE_CAND_EXT
void PredictionUnit::getAffineMotionInfo(AffineMotionInfo affineMiOut[2], int refIdxOut[2], MvField baseMv[2]) const
{

  baseMv[0] = MvField(Mv(), -1);
  baseMv[1] = MvField(Mv(), -1);
#if GPM_EXTENSION
  if (cu->geoFlag)
  {
    CHECK(!gpmAffFlag[0] && !gpmAffFlag[1], "Not GPM-affine");
    for (int list = 0; list < 2; list++)
    {
      refIdxOut[list]                                 = NOT_VALID;
      affineMiOut[list].oneSetAffineParametersPattern = 0;

      for (int gpmPartIdx = 0; gpmPartIdx < 2; gpmPartIdx++)
      {
        if (gpmAffFlag[gpmPartIdx])
        {
          CHECK(gpmPartAffType[gpmPartIdx] == AffineModel::NUM, "Invalid affine type");

          if (gpmPartRefIdx[gpmPartIdx][list] == -1)
          {
            continue;
          }

          refIdxOut[list] = gpmPartRefIdx[gpmPartIdx][list];

          int affpara[4];
          PU::deriveAffineParametersFromMVs(*this, gpmPartmvAffi[gpmPartIdx][list], affpara,
                                            gpmPartAffType[gpmPartIdx]);
          PU::storeAffParas(affpara);

          affineMiOut[list].oneSetAffineParameters[0] = (short) (affpara[0]);
          affineMiOut[list].oneSetAffineParameters[1] = (short) (affpara[1]);
          affineMiOut[list].oneSetAffineParameters[2] = (short) (affpara[2]);
          affineMiOut[list].oneSetAffineParameters[3] = (short) (affpara[3]);

          baseMv[list] = MvField(gpmPartmvAffi[gpmPartIdx][list][0], gpmPartRefIdx[gpmPartIdx][list]);
          break;
        }
      }
    }
    return;
  }
#endif
  for (int list = 0; list < 2; list++)
  {
    RefPicList eRefList                             = (list == 0) ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
    refIdxOut[list]                                 = NOT_VALID;
    affineMiOut[list].oneSetAffineParametersPattern = 0;

    if ((interDir == 1 && list == 1) || (interDir == 2 && list == 0))
    {
      continue;
    }
    refIdxOut[list] = refIdx[list];

    int affpara[4];
    PU::deriveAffineParametersFromMVs(*this, mvAffi[eRefList], affpara, (AffineModel) this->cu->affineType);
    PU::storeAffParas(affpara);

    affineMiOut[list].oneSetAffineParameters[0] = (short) (affpara[0]);
    affineMiOut[list].oneSetAffineParameters[1] = (short) (affpara[1]);
    affineMiOut[list].oneSetAffineParameters[2] = (short) (affpara[2]);
    affineMiOut[list].oneSetAffineParameters[3] = (short) (affpara[3]);


    baseMv[list] = MvField(mvAffi[list][0], refIdxOut[list]);

  }
}
#endif

// ---------------------------------------------------------------------------
// transform unit method definitions
// ---------------------------------------------------------------------------

TransformUnit::TransformUnit(const UnitArea &unit)
  : UnitArea(unit), cu(nullptr), cs(nullptr), chType(ChannelType::LUMA), next(nullptr)
{
  for( unsigned i = 0; i < MAX_NUM_TBLOCKS; i++ )
  {
    m_coeffs[i] = nullptr;
#if SIGN_PREDICTION
    m_coeffSigns[i] = nullptr;
#if JVET_Y0141_SIGN_PRED_IMPROVE
    m_coeffSignsIdx[i] = nullptr;
#endif
#endif
    m_pltIdxBuf[i] = nullptr;
  }

  m_runType.fill(nullptr);

  initData();
}

TransformUnit::TransformUnit(const ChromaFormat _chromaFormat, const Area &_area)
  : UnitArea(_chromaFormat, _area), cu(nullptr), cs(nullptr), chType(ChannelType::LUMA), next(nullptr)
{
  for( unsigned i = 0; i < MAX_NUM_TBLOCKS; i++ )
  {
    m_coeffs[i] = nullptr;
#if SIGN_PREDICTION
    m_coeffSigns[i] = nullptr;
#if JVET_Y0141_SIGN_PRED_IMPROVE
    m_coeffSignsIdx[i] = nullptr;
#endif
#endif
    m_pltIdxBuf[i] = nullptr;
  }

  m_runType.fill(nullptr);

  initData();
}

void TransformUnit::initData()
{
  for( unsigned i = 0; i < MAX_NUM_TBLOCKS; i++ )
  {
    cbf[i]           = 0;
    mtsIdx[i]        = MtsType::DCT2_DCT2;
#if JVET_AG0061_INTER_LFNST_NSPT
    lfnstIdx[i]      = 0;
#if JVET_AI0050_INTER_MTSS
    lfnstIntra[i]    = 0;
#endif
#endif
#if JVET_AK0217_INTRA_MTSS
    mdirIdx[i]       = 0;
#endif
  }
  depth              = 0;
  noResidual         = false;
  jointCbCr          = 0;
  m_chromaResScaleInv = 0;
#if INTER_CCCM
  interCccm = 0;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  intraDirStat.first = 0;
  intraDirStat.second = 0;
#endif
}

void TransformUnit::init(TCoeff** coeffs
#if SIGN_PREDICTION
  , SignType** signs
#if JVET_Y0141_SIGN_PRED_IMPROVE
  , unsigned **signsScanIdx
#endif
#endif
  , Pel** pltIdxBuf, EnumArray<PLTRunMode*, ChannelType>& runType)
{
  uint32_t numBlocks = getNumberValidTBlocks(*cs->pcv);

  for (uint32_t i = 0; i < numBlocks; i++)
  {
    m_coeffs[i] = coeffs[i];
#if SIGN_PREDICTION
    m_coeffSigns[i] = signs[i];
#if JVET_Y0141_SIGN_PRED_IMPROVE
    m_coeffSignsIdx[i] = signsScanIdx[i];
#endif
#endif
    m_pltIdxBuf[i] = pltIdxBuf[i];
  }

  for (auto chType = ChannelType::LUMA; chType <= ::getLastChannel(cs->pcv->chrFormat); chType++)
  {
    m_runType[chType] = runType[chType];
  }
}

#if SIGN_PREDICTION
void TransformUnit::initSignBuffers(const ComponentID compID)
{
  uint32_t uiWidth  = blocks[compID].width;
  uint32_t uiHeight = blocks[compID].height;

  if (cs->sps->getNumPredSigns() > 0 && uiHeight >= 4 && uiWidth >= 4)
  {
    SignBuf signBuff = getCoeffSigns(compID);
    SignType* coeff = signBuff.buf;
#if JVET_Y0141_SIGN_PRED_IMPROVE
    static_assert(SignType::BYPASS == 0, "SignType::BYPASS should be equal to 0");
    IdxBuf        signScanIdxBuff = getCoeffSignsScanIdx(compID);
    unsigned int* coeffIdx        = signScanIdxBuff.buf;
    uint32_t      spArea          = cs->sps->getSignPredArea();
    uint32_t      spWidth         = std::min(uiWidth, spArea);
    uint32_t      spHeight        = std::min(uiHeight, spArea);
#else
    constexpr uint32_t spWidth    = SIGN_PRED_FREQ_RANGE;
    constexpr uint32_t spHeight   = SIGN_PRED_FREQ_RANGE;
#endif

    for (uint32_t y = 0; y < spHeight; y++)
    {
      std::fill_n(coeff, spWidth, SignType::BYPASS);
      coeff += signBuff.stride;
#if JVET_Y0141_SIGN_PRED_IMPROVE
      std::fill_n(coeffIdx, spWidth, MAX_UINT);
      coeffIdx += signScanIdxBuff.stride;
#endif
    }
  }
}
#endif

TransformUnit& TransformUnit::operator=(const TransformUnit& other)
{
  CHECK( chromaFormat != other.chromaFormat, "Incompatible formats" );

  const int numBlocks = ::getNumberValidTBlocks(*cs->pcv);

  for (int i = 0; i < numBlocks; i++)
  {
    CHECKD( blocks[i].area() != other.blocks[i].area(), "Transformation units cover different areas" );

    const uint32_t area = blocks[i].area();

    if (m_coeffs[i] && other.m_coeffs[i] && m_coeffs[i] != other.m_coeffs[i])
    {
      std::copy_n(other.m_coeffs[i], area, m_coeffs[i]);
    }
#if SIGN_PREDICTION
    if (m_coeffSigns[i] && other.m_coeffSigns[i] && m_coeffSigns[i] != other.m_coeffSigns[i])
    {
      std::copy_n(other.m_coeffSigns[i], area, m_coeffSigns[i]);
    }
#if JVET_Y0141_SIGN_PRED_IMPROVE
    if (m_coeffSignsIdx[i] && other.m_coeffSignsIdx[i] && m_coeffSignsIdx[i] != other.m_coeffSignsIdx[i])
    {
      std::copy_n(other.m_coeffSignsIdx[i], area, m_coeffSignsIdx[i]);
    }
#endif
#endif

    if (cs->sps->getPLTMode() && m_pltIdxBuf[i] && other.m_pltIdxBuf[i] && m_pltIdxBuf[i] != other.m_pltIdxBuf[i])
    {
      std::copy_n(other.m_pltIdxBuf[i], area, m_pltIdxBuf[i]);
    }

    cbf[i]    = other.cbf[i];
    mtsIdx[i] = other.mtsIdx[i];
#if JVET_AG0061_INTER_LFNST_NSPT
    lfnstIdx[i] = other.lfnstIdx[i];
#if JVET_AI0050_INTER_MTSS
    lfnstIntra[i] = other.lfnstIntra[i];
#endif
#endif
#if JVET_AK0217_INTRA_MTSS
    mdirIdx[i] = other.mdirIdx[i];
#endif
  }

  if (cu->slice->getSPS()->getPLTMode())
  {
    for (auto chType = ChannelType::LUMA; chType <= ::getLastChannel(cs->pcv->chrFormat); chType++)
    {
      if (m_runType[chType] != nullptr && other.m_runType[chType] != nullptr
          && m_runType[chType] != other.m_runType[chType])
      {
        const uint32_t area = block(chType).area();
        std::copy_n(other.m_runType[chType], area, m_runType[chType]);
      }
    }
  }

  depth      = other.depth;
  noResidual = other.noResidual;
  jointCbCr  = other.jointCbCr;
#if INTER_CCCM
  interCccm = other.interCccm;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  intraDirStat.first = other.intraDirStat.first;
  intraDirStat.second = other.intraDirStat.second;
#endif
  return *this;
}

void TransformUnit::copyComponentFrom(const TransformUnit& other, const ComponentID i)
{
  CHECK( chromaFormat != other.chromaFormat, "Incompatible formats" );
  CHECKD( blocks[i].area() != other.blocks[i].area(), "Transformation units cover different areas" );

  const uint32_t area = blocks[i].area();

  if (m_coeffs[i] && other.m_coeffs[i] && m_coeffs[i] != other.m_coeffs[i])
  {
    std::copy_n(other.m_coeffs[i], area, m_coeffs[i]);
  }
#if SIGN_PREDICTION
  if (m_coeffSigns[i] && other.m_coeffSigns[i] && m_coeffSigns[i] != other.m_coeffSigns[i])
  {
    std::copy_n(other.m_coeffSigns[i], area, m_coeffSigns[i]);
  }
#if JVET_Y0141_SIGN_PRED_IMPROVE
  if (m_coeffSignsIdx[i] && other.m_coeffSignsIdx[i] && m_coeffSignsIdx[i] != other.m_coeffSignsIdx[i])
  {
    std::copy_n(other.m_coeffSignsIdx[i], area, m_coeffSignsIdx[i]);
  }
#endif
#endif

  if (m_pltIdxBuf[i] && other.m_pltIdxBuf[i] && m_pltIdxBuf[i] != other.m_pltIdxBuf[i])
  {
    std::copy_n(other.m_pltIdxBuf[i], area, m_pltIdxBuf[i]);
  }

  const ChannelType chType = toChannelType(i);
  if (i == getFirstComponentOfChannel(chType))
  {
    if (m_runType[chType] != nullptr && other.m_runType[chType] != nullptr
        && m_runType[chType] != other.m_runType[chType])
    {
      std::copy_n(other.m_runType[chType], area, m_runType[chType]);
    }
  }

  cbf[i]     = other.cbf[i];
  mtsIdx[i]  = other.mtsIdx[i];
  depth      = other.depth;
#if JVET_AG0061_INTER_LFNST_NSPT
  lfnstIdx[i] = other.lfnstIdx[i];
#if JVET_AI0050_INTER_MTSS
  lfnstIntra[i] = other.lfnstIntra[i];
#endif
#endif
#if JVET_AK0217_INTRA_MTSS
  mdirIdx[i] = other.mdirIdx[i];
#endif
  noResidual = other.noResidual;
  jointCbCr  = isChroma(i) ? other.jointCbCr : jointCbCr;
#if INTER_CCCM
  interCccm = other.interCccm;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  intraDirStat.first = other.intraDirStat.first;
  intraDirStat.second = other.intraDirStat.second;
#endif
}

       CoeffBuf TransformUnit::getCoeffs(const ComponentID id)       { return  CoeffBuf(m_coeffs[id], blocks[id]); }
const CCoeffBuf TransformUnit::getCoeffs(const ComponentID id) const { return CCoeffBuf(m_coeffs[id], blocks[id]); }
#if SIGN_PREDICTION
       SignBuf TransformUnit::getCoeffSigns(const ComponentID id)       { return  SignBuf(m_coeffSigns[id], blocks[id]); }
const CSignBuf TransformUnit::getCoeffSigns(const ComponentID id) const { return CSignBuf(m_coeffSigns[id], blocks[id]); }
#if JVET_Y0141_SIGN_PRED_IMPROVE
       IdxBuf TransformUnit::getCoeffSignsScanIdx(const ComponentID id)       { return  IdxBuf(m_coeffSignsIdx[id], blocks[id]); }
const CIdxBuf TransformUnit::getCoeffSignsScanIdx(const ComponentID id) const { return CIdxBuf(m_coeffSignsIdx[id], blocks[id]); }
#endif
#endif

       PelBuf       TransformUnit::getcurPLTIdx(const ComponentID id)         { return        PelBuf(m_pltIdxBuf[id], blocks[id]); }
const CPelBuf       TransformUnit::getcurPLTIdx(const ComponentID id)   const { return       CPelBuf(m_pltIdxBuf[id], blocks[id]); }

PLTtypeBuf        TransformUnit::getrunType(const ChannelType id) { return PLTtypeBuf(m_runType[id], block(id)); }
const CPLTtypeBuf TransformUnit::getrunType(const ChannelType id) const
{
  return CPLTtypeBuf(m_runType[id], block(id));
}

       PLTescapeBuf TransformUnit::getescapeValue(const ComponentID id)       { return  PLTescapeBuf(m_coeffs[id], blocks[id]); }
const CPLTescapeBuf TransformUnit::getescapeValue(const ComponentID id) const { return CPLTescapeBuf(m_coeffs[id], blocks[id]); }

      Pel*          TransformUnit::getPLTIndex   (const ComponentID id)       { return  m_pltIdxBuf[id];    }
      PLTRunMode*   TransformUnit::getRunTypes(const ChannelType id) { return m_runType[id]; }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
int TransformUnit::countNonZero()
{
  if (!cbf[0])
  {
    return 0;
  }
  int count = 0;
  auto areaY = Y();
  auto coeffY = m_coeffs[0];
  int blksize = areaY.width * areaY.height;
  for (auto i = 0; i < blksize; ++i)
  {
    if (coeffY[i])
    {
      count++;
    }
  }
  return count;
}
#endif

  void TransformUnit::checkTuNoResidual(unsigned idx)
  {
    if (CU::getSbtIdx(cu->sbtInfo) == SBT_OFF_DCT)
    {
      return;
    }

    if ((CU::getSbtPos(cu->sbtInfo) == SBT_POS0 && idx == 1) || (CU::getSbtPos(cu->sbtInfo) == SBT_POS1 && idx == 0))
    {
      noResidual = true;
    }
#if JVET_AJ0260_SBT_CORNER_MODE
    else if( CU::getSbtIdx( cu->sbtInfo ) == SBT_QUAD )
    {
      noResidual = CU::getSbtPos( cu->sbtInfo ) != idx ? true : false;
    }
    else if( CU::getSbtIdx( cu->sbtInfo ) == SBT_QUARTER )
    {
      if( CU::getSbtPos( cu->sbtInfo ) == 0 && idx == 0 )
      {
        noResidual = false;
      }
      else if( CU::getSbtPos( cu->sbtInfo ) == 1 && idx == 3 )
      {
        noResidual = false;
      }
      else if( CU::getSbtPos( cu->sbtInfo ) == 2 && idx == 12 )
      {
        noResidual = false;
      }
      else if( CU::getSbtPos( cu->sbtInfo ) == 3 && idx == 15 )
      {
        noResidual = false;
      }
      else
      {
        noResidual = true;
      }
    }
#endif
  }

int TransformUnit::getTbAreaAfterCoefZeroOut(ComponentID compID) const
{
  int tbArea = blocks[compID].width * blocks[compID].height;
  int tbZeroOutWidth = blocks[compID].width;
  int tbZeroOutHeight = blocks[compID].height;

#if !TU_256
  if (cs->sps->getMtsEnabled() && cu->sbtInfo != 0 && blocks[compID].width <= 32 && blocks[compID].height <= 32
      && compID == COMPONENT_Y)
  {
    tbZeroOutWidth = (blocks[compID].width == 32) ? 16 : tbZeroOutWidth;
    tbZeroOutHeight = (blocks[compID].height == 32) ? 16 : tbZeroOutHeight;
  }
#endif
  tbZeroOutWidth  = getNonzeroTuSize(tbZeroOutWidth);
  tbZeroOutHeight = getNonzeroTuSize(tbZeroOutHeight);
  tbArea = tbZeroOutWidth * tbZeroOutHeight;
  return tbArea;
}

int          TransformUnit::getChromaAdj()                     const { return m_chromaResScaleInv; }
void         TransformUnit::setChromaAdj(int i)                      { m_chromaResScaleInv = i;    }
