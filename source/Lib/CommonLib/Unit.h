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

/** \file     Unit.h
 *  \brief    defines unit as a set of blocks and basic unit types (coding, prediction, transform)
 */

#ifndef __UNIT__
#define __UNIT__

#include "CommonDef.h"
#include "Common.h"
#include "Mv.h"
#include "MotionInfo.h"
#include "ChromaFormat.h"
#if JVET_AJ0249_NEURAL_NETWORK_BASED
#include <array>
#endif

// ---------------------------------------------------------------------------
// tools
// ---------------------------------------------------------------------------
struct PLTBuf {
  uint8_t        curPLTSize[MAX_NUM_CHANNEL_TYPE];
  Pel            curPLT[MAX_NUM_COMPONENT][MAXPLTPREDSIZE];
};
inline Position recalcPosition(const ChromaFormat _cf, const ComponentID srcCId, const ComponentID dstCId, const Position &pos)
{
  if( toChannelType( srcCId ) == toChannelType( dstCId ) )
  {
    return pos;
  }
  else if (isLuma(srcCId) && isChroma(dstCId))
  {
    return Position(pos.x >> getComponentScaleX(dstCId, _cf), pos.y >> getComponentScaleY(dstCId, _cf));
  }
  else
  {
    return Position(pos.x << getComponentScaleX(srcCId, _cf), pos.y << getComponentScaleY(srcCId, _cf));
  }
}

inline Position recalcPosition( const ChromaFormat _cf, const ChannelType srcCHt, const ChannelType dstCHt, const Position &pos )
{
  if( srcCHt == dstCHt )
  {
    return pos;
  }
  else if( isLuma( srcCHt ) && isChroma( dstCHt ) )
  {
    return Position( pos.x >> getChannelTypeScaleX( dstCHt, _cf ), pos.y >> getChannelTypeScaleY( dstCHt, _cf ) );
  }
  else
  {
    return Position( pos.x << getChannelTypeScaleX( srcCHt, _cf ), pos.y << getChannelTypeScaleY( srcCHt, _cf ) );
  }
}

inline Size recalcSize( const ChromaFormat _cf, const ComponentID srcCId, const ComponentID dstCId, const Size &size )
{
  if( toChannelType( srcCId ) == toChannelType( dstCId ) )
  {
    return size;
  }
  else if( isLuma( srcCId ) && isChroma( dstCId ) )
  {
    return Size( size.width >> getComponentScaleX( dstCId, _cf ), size.height >> getComponentScaleY( dstCId, _cf ) );
  }
  else
  {
    return Size( size.width << getComponentScaleX( srcCId, _cf ), size.height << getComponentScaleY( srcCId, _cf ) );
  }
}

inline Size recalcSize( const ChromaFormat _cf, const ChannelType srcCHt, const ChannelType dstCHt, const Size &size )
{
  if( srcCHt == dstCHt )
  {
    return size;
  }
  else if( isLuma( srcCHt ) && isChroma( dstCHt ) )
  {
    return Size( size.width >> getChannelTypeScaleX( dstCHt, _cf ), size.height >> getChannelTypeScaleY( dstCHt, _cf ) );
  }
  else
  {
    return Size( size.width << getChannelTypeScaleX( srcCHt, _cf ), size.height << getChannelTypeScaleY( srcCHt, _cf ) );
  }
}

// ---------------------------------------------------------------------------
// block definition
// ---------------------------------------------------------------------------

struct CompArea : public Area
{
  CompArea() : Area(), chromaFormat(ChromaFormat::UNDEFINED), compID(MAX_NUM_TBLOCKS) {}
  CompArea(const ComponentID _compID, const ChromaFormat _cf, const Area &_area, const bool isLuma = false)                                          : Area(_area),          chromaFormat(_cf), compID(_compID) { if (isLuma) xRecalcLumaToChroma(); }
  CompArea(const ComponentID _compID, const ChromaFormat _cf, const Position& _pos, const Size& _size, const bool isLuma = false)                    : Area(_pos, _size),    chromaFormat(_cf), compID(_compID) { if (isLuma) xRecalcLumaToChroma(); }
  CompArea(const ComponentID _compID, const ChromaFormat _cf, const uint32_t _x, const uint32_t _y, const uint32_t _w, const uint32_t _h, const bool isLuma = false) : Area(_x, _y, _w, _h), chromaFormat(_cf), compID(_compID) { if (isLuma) xRecalcLumaToChroma(); }

  ChromaFormat chromaFormat;
  ComponentID compID;

  Position chromaPos() const;
  Position lumaPos()   const;

  Size     chromaSize() const;
  Size     lumaSize()   const;

  Position compPos( const ComponentID compID ) const;
  Position chanPos( const ChannelType chType ) const;

  Position topLeftComp    (const ComponentID _compID) const { return recalcPosition(chromaFormat, compID, _compID, *this);                                                     }
  Position topRightComp   (const ComponentID _compID) const { return recalcPosition(chromaFormat, compID, _compID, { (PosType) (x + width - 1), y                          }); }
  Position bottomLeftComp (const ComponentID _compID) const { return recalcPosition(chromaFormat, compID, _compID, { x                        , (PosType) (y + height - 1 )}); }
  Position bottomRightComp(const ComponentID _compID) const { return recalcPosition(chromaFormat, compID, _compID, { (PosType) (x + width - 1), (PosType) (y + height - 1 )}); }

  bool valid() const
  {
    return chromaFormat != ChromaFormat::UNDEFINED && compID < MAX_NUM_TBLOCKS && width != 0 && height != 0;
  }

  const bool operator==(const CompArea &other) const
  {
    if (chromaFormat != other.chromaFormat) return false;
    if (compID       != other.compID)       return false;

    return Position::operator==(other) && Size::operator==(other);
  }

  const bool operator!=(const CompArea &other) const { return !(operator==(other)); }

#if REUSE_CU_RESULTS_WITH_MULTIPLE_TUS || CONVERT_NUM_TU_SPLITS_TO_CFG
  void     resizeTo          (const Size& newSize)          { Size::resizeTo(newSize); }
#endif
  void     repositionTo      (const Position& newPos)       { Position::repositionTo(newPos); }
  void     positionRelativeTo(const CompArea& origCompArea) { Position::relativeTo(origCompArea); }

private:

  void xRecalcLumaToChroma();
};

inline CompArea clipArea(const CompArea &compArea, const Area &boundingBox)
{
  return CompArea(compArea.compID, compArea.chromaFormat, clipArea((const Area&) compArea, boundingBox));
}

// ---------------------------------------------------------------------------
// unit definition
// ---------------------------------------------------------------------------

using UnitBlocksType = static_vector<CompArea, MAX_NUM_TBLOCKS>;

struct UnitArea
{
  ChromaFormat chromaFormat;
  UnitBlocksType blocks;

  UnitArea() : chromaFormat(ChromaFormat::UNDEFINED) {}
  UnitArea(const ChromaFormat _chromaFormat);
  UnitArea(const ChromaFormat _chromaFormat, const Area &area);
  UnitArea(const ChromaFormat _chromaFormat, const CompArea  &blkY);
  UnitArea(const ChromaFormat _chromaFormat,       CompArea &&blkY);
  UnitArea(const ChromaFormat _chromaFormat, const CompArea  &blkY, const CompArea  &blkCb, const CompArea  &blkCr);
  UnitArea(const ChromaFormat _chromaFormat,       CompArea &&blkY,       CompArea &&blkCb,       CompArea &&blkCr);

        CompArea& Y()                                  { return blocks[COMPONENT_Y];  }
  const CompArea& Y()                            const { return blocks[COMPONENT_Y];  }
        CompArea& Cb()                                 { return blocks[COMPONENT_Cb]; }
  const CompArea& Cb()                           const { return blocks[COMPONENT_Cb]; }
        CompArea& Cr()                                 { return blocks[COMPONENT_Cr]; }
  const CompArea& Cr()                           const { return blocks[COMPONENT_Cr]; }

  CompArea       &block(const ChannelType ct) { return blocks[getFirstComponentOfChannel(ct)]; }
  CompArea const &block(const ChannelType ct) const { return blocks[getFirstComponentOfChannel(ct)]; }

  CompArea       &block(const ComponentID comp) { return blocks[comp]; }
  const CompArea& block(const ComponentID comp) const { return blocks[comp]; }

  bool contains(const UnitArea& other) const;
  bool contains(const UnitArea& other, const ChannelType chType) const;

        CompArea& operator[]( const int n )       { return blocks[n]; }
  const CompArea& operator[]( const int n ) const { return blocks[n]; }

  const bool operator==(const UnitArea &other) const
  {
    if (chromaFormat != other.chromaFormat)   return false;
    if (blocks.size() != other.blocks.size()) return false;

    for (uint32_t i = 0; i < blocks.size(); i++)
    {
      if (blocks[i] != other.blocks[i]) return false;
    }

    return true;
  }

#if REUSE_CU_RESULTS_WITH_MULTIPLE_TUS || CONVERT_NUM_TU_SPLITS_TO_CFG
  void resizeTo    (const UnitArea& unit);
#endif
  void repositionTo(const UnitArea& unit);

  const bool operator!=(const UnitArea &other) const { return !(*this == other); }

  const Position& lumaPos () const { return Y(); }
  const Size&     lumaSize() const { return Y(); }

  const Position& chromaPos () const { return Cb(); }
  const Size&     chromaSize() const { return Cb(); }

  UnitArea singleChan(const ChannelType chType) const;

  const SizeType  lwidth()  const { return Y().width; }  /*! luma width  */
  const SizeType  lheight() const { return Y().height; } /*! luma height */

  const PosType   lx() const { return Y().x; }           /*! luma x-pos */
  const PosType   ly() const { return Y().y; }           /*! luma y-pos */

  bool valid() const { return chromaFormat != ChromaFormat::UNDEFINED && blocks.size() > 0; }
};

inline UnitArea clipArea(const UnitArea &area, const UnitArea &boundingBox)
{
  UnitArea ret(area.chromaFormat);

  for (uint32_t i = 0; i < area.blocks.size(); i++)
  {
    ret.blocks.push_back(clipArea(area.blocks[i], boundingBox.blocks[i]));
  }

  return ret;
}

struct UnitAreaRelative : public UnitArea
{
  UnitAreaRelative(const UnitArea& origUnit, const UnitArea& unit)
  {
    *((UnitArea*)this) = unit;
    for(uint32_t i = 0; i < blocks.size(); i++)
    {
      blocks[i].positionRelativeTo(origUnit.blocks[i]);
    }
  }
};

class SPS;
class VPS;
class DCI;
class PPS;
class Slice;

// ---------------------------------------------------------------------------
// coding unit
// ---------------------------------------------------------------------------

#include "Buffer.h"

struct TransformUnit;
struct PredictionUnit;
class  CodingStructure;
#if JVET_AG0152_SGPM_ITMP_IBC
struct SgpmInfo
{
  int splitDir;
  int mode0;
  int mode1;
  Mv   sgpmBv0;
  Mv   sgpmBv1;
#if RSGPM
  bool isRegression;
  AffineBlendingModel blendModel;
  SgpmInfo() : splitDir(0), mode0(0), mode1(0), sgpmBv0(0, 0), sgpmBv1(0, 0), isRegression(false), blendModel(AffineBlendingModel(5, 1, 31)) {}
  SgpmInfo(const int sd, const int sm0, const int sm1, const Mv sbv0, const Mv sbv1, bool isR, AffineBlendingModel bM) : splitDir(sd), mode0(sm0), mode1(sm1), sgpmBv0(sbv0), sgpmBv1(sbv1), isRegression(isR), blendModel(bM) {}
#else
  SgpmInfo() : splitDir(0), mode0(0), mode1(0), sgpmBv0(0, 0), sgpmBv1(0, 0) {}
  SgpmInfo(const int sd, const int sm0, const int sm1, const Mv sbv0, const Mv sbv1) : splitDir(sd), mode0(sm0), mode1(sm1), sgpmBv0(sbv0), sgpmBv1(sbv1) {}
#endif

  SgpmInfo& operator=(const SgpmInfo& other)
  {
    splitDir = other.splitDir;
    mode0 = other.mode0;
    mode1 = other.mode1;
    sgpmBv0 = other.sgpmBv0;
    sgpmBv1 = other.sgpmBv1;
#if RSGPM
    isRegression = other.isRegression;
    blendModel.copy(other.blendModel);
#endif
    return *this;
  }

  bool isSame(const SgpmInfo& cmp) {
    return (splitDir == cmp.splitDir
      && mode0 == cmp.mode0
      && mode1 == cmp.mode1
      && sgpmBv0 == cmp.sgpmBv0
      && sgpmBv1 == cmp.sgpmBv1
#if RSGPM
      && isRegression == cmp.isRegression
      && blendModel.isSame(cmp.blendModel)
#endif
      );
  }
};
#endif
struct CodingUnit : public UnitArea
{
  CodingStructure *cs;
  Slice *slice;
  ChannelType    chType;

  PredMode       predMode;

  uint8_t depth;     // number of all splits, applied with generalized splits
  uint8_t qtDepth;   // number of applied quad-splits, before switching to the multi-type-tree (mtt)
  // a triple split would increase the mtDepth by 1, but the qtDepth by 2 in the first and last part and by 1 in the
  // middle part (because of the 1-2-1 split proportions)
  uint8_t        btDepth;   // number of binary splits after switching to MTT
  uint8_t        mtDepth;   // number of splits after switching to MTT (equals btDepth if only binary splits)
#if JVET_AH0135_TEMPORAL_PARTITIONING
  uint8_t        mtImplicitDepth;
#endif
  int8_t         chromaQpAdj;
  int8_t         qp;
  SplitSeries    splitSeries;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  TreeType       treeType;
  ModeType       modeType;
  ModeTypeSeries modeTypeSeries;
#endif
  bool           skip;
  bool           mmvdSkip;
  bool           affine;
  AffineModel    affineType;
  bool           colorTransform;
  bool           geoFlag;
  BdpcmMode      bdpcmMode;
  BdpcmMode      bdpcmModeChroma;
  uint8_t        imv;
  bool           rootCbf;
  uint8_t        sbtInfo;
  TileIdx        tileIdx;
  uint8_t        mtsFlag;
#if JVET_AG0061_INTER_LFNST_NSPT
  uint8_t        lfnstFlag;
#if JVET_AI0050_INTER_MTSS
  uint8_t        lfnstIntra;
#endif
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AG0061_INTER_LFNST_NSPT
  int            dimdDerivedIntraDir;
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST || JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
  int            dimdDerivedIntraDir2nd;
#endif
#if JVET_AG0146_DIMD_ITMP_IBC
  bool           isBvDimd;
  Mv             bvDimd;
#endif
  uint8_t        lfnstIdx;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  std::array<std::array<uint32_t, NUM_INDICES_REP>, MAX_NUM_COMPONENT> indicesRepresentationPnn;
  bool           lfnstSecFlag;
#endif
  uint8_t        bcwIdx;
#if INTER_LIC
  bool           licFlag;
#if JVET_AG0276_NLIC
  bool           altLMFlag;
  AltLMInterUnit altLMParaUnit;
  AltLMInterUnit altLMBRParaUnit;
#if ENABLE_OBMC
  AltLMInterUnit secAltLMParaUnit;
#endif
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool           licInheritPara;
#endif
#endif
#if INTER_LIC || INTRA_OBMC
  int            licScale[2][3];
  int            licOffset[2][3];
#endif
  int8_t         refIdxBi[2];
  bool           mipFlag;
#if JVET_AC0105_DIRECTIONAL_PLANAR
  PlanarMode     plIdx;
#endif
#if DIMD
  bool           dimdFlag;
  DimdInfo       dimdInfo;
  int8_t         dimdChromaMode;
#if JVET_AH0136_CHROMA_REORDERING
  int8_t         dimdChromaModes[DIMD_FUSION_NUM - 1];
#endif
  bool           obicFlag;
  ObicInfo       obicInfo;
#endif
#if JVET_AK0064_CCP_LFNST_NSPT
  int8_t         ccpChromaDimdMode[4];   // jointCbCr: 0,1,2,3
#endif
#if JVET_AK0059_MDIP
  bool           mdipFlag;
  int            mdipMode;
  bool           isModeExcluded;
  int            excludingMode[EXCLUDING_MODE_NUM];
#endif
#if TIMD || SGPM
  bool           timdFlag;
  TimdInfo       timdInfo;
#if TIMD
  int            timdMrg;
  // If non-negative, gives the number of TIMD-merge candidates.
  // If negative, indicates TIMD-merge candidates have not yet been derived.
  int            timdMrgCand;
  TimdInfo       timdMrgList[NUM_TIMD_MERGE_MODES];
#endif
#endif

#if MIP_DIMD_LFNST
  int8_t         mipDimdMode;
#endif
#if SGPM
  bool           sgpmFlag;
  SgpmInfo       sgpmList[SGPM_NUM];
  uint8_t        sgpmIdx;
#if RSGPM || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  int            sgpmDimdMode;
#endif
#endif
#if EIP
  bool eipFlag;
  bool              eipMerge;
  EipModelCandidate eipModel;
  bool              eipMmFlag;
#endif
#if TMRL
  bool           tmrlFlag;
  uint8_t        tmrlListIdx;
#endif

#if INTRA_TMP
  bool           tmpFlag;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
  int            intraTmpDimdMode;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  int            tmpXdisp;
  int            tmpYdisp;
#endif
  bool           tmpFlmFlag;
#if JVET_AG0136_INTRA_TMP_LIC
  bool           tmpLicFlag;
#endif
  uint8_t        tmpIdx;
  bool           tmpFusionFlag;
  int            tmpIsSubPel;
  int            tmpSubPelIdx;
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int            tmpFracIdx;
#endif
#endif

#if JVET_AH0136_CHROMA_REORDERING
  int8_t         chromaList[NUM_NONLM_CHROMA_MODE];
#endif

#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  static_vector<int, 2> candModeListForTransform;
#endif
#if JVET_AK0217_INTRA_MTSS
  static_vector<int, MTSS_LIST_SIZE> candModeListForTransformMtss;
  static_vector<int, MTSS_LIST_SIZE> candCostListForTransformMtss;
#endif
#if JVET_AC0112_IBC_LIC
  bool           ibcLicFlag;
#endif
#if JVET_AA0070_RRIBC
  int            rribcFlipType;
#endif
  uint8_t        smvdMode;
  bool           useEscape[MAX_NUM_CHANNEL_TYPE];
  bool           useRotation[MAX_NUM_CHANNEL_TYPE];
  bool           reuseflag[MAX_NUM_CHANNEL_TYPE][MAXPLTPREDSIZE];
  uint8_t        lastPLTSize[MAX_NUM_CHANNEL_TYPE];
  uint8_t        reusePLTSize[MAX_NUM_CHANNEL_TYPE];
  uint8_t        curPLTSize[MAX_NUM_CHANNEL_TYPE];
  Pel            curPLT[MAX_NUM_COMPONENT][MAXPLTSIZE];

#if ENABLE_OBMC
  bool           obmcFlag;
  bool           isobmcMC;
#endif
#if GREEN_METADATA_SEI_ENABLED
  FeatureCounterStruct m_featureCounter;
#endif

  CodingUnit() : chType(ChannelType::LUMA) {}
  CodingUnit(const UnitArea &unit);
  CodingUnit(const ChromaFormat _chromaFormat, const Area &area);

  CodingUnit& operator=( const CodingUnit& other );

  void initData();

  unsigned    idx;
  CodingUnit *next;

  PredictionUnit *firstPU;
  PredictionUnit *lastPU;

  TransformUnit *firstTU;
  TransformUnit *lastTU;

  const uint8_t     getSbtIdx() const { assert( ( ( sbtInfo >> 0 ) & 0xf ) < NUMBER_SBT_IDX ); return ( sbtInfo >> 0 ) & 0xf; }
  const uint8_t     getSbtPos() const { return ( sbtInfo >> 4 ) & 0x3; }
  void              setSbtIdx( uint8_t idx ) { CHECK( idx >= NUMBER_SBT_IDX, "sbt_idx wrong" ); sbtInfo = ( idx << 0 ) + ( sbtInfo & 0xf0 ); }
  void              setSbtPos( uint8_t pos ) { CHECK( pos >= 4, "sbt_pos wrong" ); sbtInfo = ( pos << 4 ) + ( sbtInfo & 0xcf ); }
  uint8_t           getSbtTuSplit() const;
  const uint8_t     checkAllowedSbt() const;
#if !CCLM_LATENCY_RESTRICTION_RMV
  const bool        checkCCLMAllowed() const;
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const bool        isSepTree() const;
  const bool        isLocalSepTree() const;
  const bool        isConsInter() const { return modeType == MODE_TYPE_INTER; }
  const bool        isConsIntra() const { return modeType == MODE_TYPE_INTRA; }
#endif
#if JVET_AJ0260_SBT_CORNER_MODE
  const int         getSbtTuIdx() const;
#endif

  BdpcmMode getBdpcmMode(const ComponentID compId) const { return isLuma(compId) ? bdpcmMode : bdpcmModeChroma; }

  int getNumAffineMvs() const { return affineType == AffineModel::_6_PARAMS ? 3 : 2; }
};

// ---------------------------------------------------------------------------
// prediction unit
// ---------------------------------------------------------------------------

using MergeIdxPair = std::array<uint8_t, 2>;
#if JVET_Z0050_CCLM_SLOPE
struct CclmOffsets
{
  int8_t cb0 = 0;
  int8_t cr0 = 0;
  int8_t cb1 = 0;
  int8_t cr1 = 0;

  bool isActive() const { return cb0 || cr0 || cb1 || cr1; }
  void setAllZero() { cb0 = 0;  cr0 = 0;  cb1 = 0;  cr1 = 0; }
  void setOffsets(int b0, int r0, int b1, int r1) { cb0 = b0; cr0 = r0; cb1 = b1; cr1 = r1; }
  void setOffset(ComponentID c, int model, int v)
  {
    if (c == COMPONENT_Cb)
    {
      if (model == 0)
      {
        cb0 = v;
      }
      else
      {
        cb1 = v;
      }
    }
    else
    {
      if (model == 0)
      {
        cr0 = v;
      }
      else
      {
        cr1 = v;
      }
    }
  }
};
#endif
struct IntraPredictionData
{
  bool      parseLumaMode = false;
  int8_t    candId = -1;
  bool      parseChromaMode = false;
  bool      mpmFlag = false;
  int8_t    intraPredIdx = -1;
#if SECONDARY_MPM
  bool      secondMpmFlag = false;
#endif
  EnumArray<uint32_t, ChannelType> intraDir;
#if SGPM
  EnumArray<uint32_t, ChannelType> intraDir1;
#endif
  bool      mipTransposedFlag;
  uint8_t   multiRefIdx;
#if DIMD
  bool      isChromaFusion;
#endif
#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int       cccmFlag;
  int       cccmNoSubFlag;
  int       cccmMultiFilterIdx;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int       decoderDerivedCcpMode;
  int       decoderDerivedNonLocalCCPFusion;
#endif
#if JVET_Z0050_CCLM_SLOPE
  CclmOffsets cclmOffsets;
#endif
#if JVET_AA0126_GLM
  int       glmIdc;
#endif
#if JVET_AD0120_LBCCP || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int       lbccpFlag;
#endif
#if TMRL_CHROMA
  int       chromaMrlIdx;
  bool      chromaTmrlFlag;
  int       chromaTmrlIdx;
#endif
#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int                           idxIntraCcpMerge;
  CcpModelCandidate             curCand;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  int       ccpMergeAdjustFlag;
#endif
};

struct InterPredictionData
{
#if JVET_AL0160_SBSMVP
  int8_t      colIdx;
#endif
  bool    mergeFlag;
  bool    regularMergeFlag;
  uint8_t mergeIdx;
  uint8_t geoSplitDir;

  MergeIdxPair geoMergeIdx;
#if GPM_EXTENSION
  bool         gpmIntraFlag;
  uint8_t      gpmAffFlag[2];

  int8_t       gpmPartRefIdx[2][NUM_REF_PIC_LIST_01];
  AffineModel  gpmPartAffType[2];
  Mv           gpmPartmvAffi[2][NUM_REF_PIC_LIST_01][AFFINE_MAX_NUM_CP];

  bool         geoMMVDFlag[2];
  uint8_t      geoMMVDIdx[2];

  int8_t       geoBldIdx;

  int8_t       gpmDirMode; // 0: use uni list gen, 1 : use bi list gen
  bool         gpmDmvrRefine[2];
#endif

  bool    mmvdMergeFlag;
  MmvdIdx mmvdMergeIdx;
#if JVET_AA0061_IBC_MBVD
  bool    ibcMbvdMergeFlag;
  int     ibcMbvdMergeIdx;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  int         ibcMergeIdx1;
#endif
#if JVET_AC0112_IBC_CIIP
  bool        ibcCiipFlag;
  int         ibcCiipIntraIdx;
#endif
#if JVET_AC0112_IBC_GPM
  bool        ibcGpmFlag;
  uint8_t     ibcGpmSplitDir;
  uint8_t     ibcGpmMergeIdx0;
  uint8_t     ibcGpmMergeIdx1;
  uint8_t     ibcGpmBldIdx;
#endif
#if AFFINE_MMVD
  bool    afMmvdFlag;
  uint8_t afMmvdBaseIdx; // base vector's merge index at the affine merge list, excluding sbTmvp
  uint8_t afMmvdStep;
  uint8_t afMmvdDir;
#endif
#if INTER_LIC
  bool    mergeOppositeLic;
  bool    affineOppositeLic;
#endif
  uint8_t interDir;
  uint8_t mvpIdx[NUM_REF_PIC_LIST_01];
  uint8_t mvpNum[NUM_REF_PIC_LIST_01];
  Mv      mvd[NUM_REF_PIC_LIST_01];
  Mv      mv[NUM_REF_PIC_LIST_01];
#if MULTI_HYP_PRED && JVET_AG0276_NLIC && INTER_LIC
  Mv      orgMv4AltLM[NUM_REF_PIC_LIST_01];
#endif
#if GDR_ENABLED
  bool      mvSolid[NUM_REF_PIC_LIST_01];
  bool      mvValid[NUM_REF_PIC_LIST_01];
  bool      mvpSolid[NUM_REF_PIC_LIST_01];
  MvpType   mvpType[NUM_REF_PIC_LIST_01];
  Position  mvpPos[NUM_REF_PIC_LIST_01];
#endif
#if AMVP_MERGE_MODE || JVET_AE0169_BIPREDICTIVE_IBC
  bool      amvpMergeModeFlag[NUM_REF_PIC_LIST_01];
#endif
#if ADAPT_DMVR
  bool      bmMergeFlag;
  uint8_t   bmDir;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  uint8_t   affBMMergeFlag;
  uint8_t   affBMDir;
#endif
  int8_t    refIdx[NUM_REF_PIC_LIST_01];
  MergeType mergeType;
#if MULTI_PASS_DMVR
  bool      bdmvrRefine;
#else
  Mv        mvdL0SubPu[MAX_NUM_SUBCU_DMVR];
#endif
#if MULTI_PASS_DMVR_EXTENSION
  int       availableBdofRefinedMv;
#endif
  bool      dmvrImpreciseMv;
  Mv        mvdAffi [NUM_REF_PIC_LIST_01][3];
  Mv        mvAffi[NUM_REF_PIC_LIST_01][3];
#if AFFINE_DMVR
  Mv        mvAffiRefined[NUM_REF_PIC_LIST_01][3];
#endif
#if GDR_ENABLED
  bool      mvAffiSolid[NUM_REF_PIC_LIST_01][3];
  bool      mvAffiValid[NUM_REF_PIC_LIST_01][3];
  MvpType   mvAffiType[NUM_REF_PIC_LIST_01][3];
  Position  mvAffiPos[NUM_REF_PIC_LIST_01][3];
#endif
  bool      ciipFlag;
#if JVET_AG0135_AFFINE_CIIP
  bool      ciipAffine;
#endif
#if CIIP_EXTENSION
  bool      ciipPDPC;
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  int       mvsdIdx[NUM_REF_PIC_LIST_01];
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  MvdSuffixInfo bvdSuffixInfo;
#endif

  Mv        bv;                             // block vector for IBC
  Mv        bvd;                            // block vector difference for IBC
  uint8_t   mmvdEncOptMode;                  // 0: no action 1: skip chroma MC for MMVD candidate pre-selection 2: skip chroma MC and BIO for MMVD candidate pre-selection
#if MULTI_HYP_PRED
  MultiHypVec addHypData;
  int8_t      numAddHyps;
  int8_t      numSignalledHyps;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  bool      amvpSbTmvpFlag;
  int8_t    amvpSbTmvpMvdIdx;
#endif
};

struct PredictionUnit : public UnitArea, public IntraPredictionData, public InterPredictionData
{
  CodingUnit      *cu;
  CodingStructure *cs;
  ChannelType      chType;

  // constructors
#if MULTI_PASS_DMVR
  PredictionUnit() : chType(ChannelType::LUMA) { initData(); }
#else
  PredictionUnit() : chType(ChannelType::LUMA) {}
#endif
  PredictionUnit(const UnitArea &unit);
  PredictionUnit(const ChromaFormat _chromaFormat, const Area &area);

  void initData();

  inline PredictionUnit& operator=(const IntraPredictionData& predData)
  {
    *static_cast<IntraPredictionData*>(this) = predData;
    return *this;    
  }
  inline PredictionUnit& operator=(const InterPredictionData& predData)
  {
    *static_cast<InterPredictionData*>(this) = predData;
    return *this;  
  }
  inline PredictionUnit& operator=(const PredictionUnit& other)
  {
    *static_cast<IntraPredictionData*>(this) = other;
    *static_cast<InterPredictionData*>(this) = other;
    return *this;    
  }
  PredictionUnit& operator=(const MotionInfo& mi);

  unsigned        idx;

  PredictionUnit *next;

  // for accessing motion information, which can have higher resolution than PUs (should always be used, when accessing neighboring motion information)
  const MotionInfo& getMotionInfo() const;
  const MotionInfo& getMotionInfo( const Position& pos ) const;
  MotionBuf         getMotionBuf();
  CMotionBuf        getMotionBuf() const;
#if AFFINE_MERGE_CAND_EXT
  void              getAffineMotionInfo(AffineMotionInfo affineMiOut[2], int refIdxOut[2], MvField baseMv[2]) const;
#endif
  bool checkUseInterLayerRef() const;
  bool isAffineBlock() const {return cu->affine && mergeType != MergeType::SUBPU_ATMVP;}
#if JVET_AC0104_IBC_BVD_PREDICTION
  bool              isBvdPredApplicable() const;
#endif
#if JVET_AA0070_RRIBC
  uint32_t          getBvType() const;
#endif
};

// ---------------------------------------------------------------------------
// transform unit
// ---------------------------------------------------------------------------

struct TransformUnit : public UnitArea
{
  CodingUnit      *cu;
  CodingStructure *cs;
  ChannelType      chType;
  int              m_chromaResScaleInv;

  uint8_t        depth;

  std::array<MtsType, MAX_NUM_TBLOCKS> mtsIdx;
#if JVET_AG0061_INTER_LFNST_NSPT
  std::array<uint8_t, MAX_NUM_TBLOCKS> lfnstIdx;
#if JVET_AI0050_INTER_MTSS
  std::array<uint8_t, MAX_NUM_TBLOCKS> lfnstIntra;
#endif
#endif
#if JVET_AK0217_INTRA_MTSS
  std::array<uint8_t, MAX_NUM_TBLOCKS> mdirIdx;
#endif

  bool           noResidual;
  uint8_t        jointCbCr;
  uint8_t        cbf        [ MAX_NUM_TBLOCKS ];
#if JVET_AE0102_LFNST_CTX
  int            lastPosition[MAX_NUM_TBLOCKS];
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  std::pair<uint32_t, uint32_t> intraDirStat;
#endif
#if INTER_CCCM
  int8_t         interCccm;
#endif
  TransformUnit() : chType(ChannelType::LUMA) {}
  TransformUnit(const UnitArea& unit);
  TransformUnit(const ChromaFormat _chromaFormat, const Area &area);

  void initData();

  unsigned       idx;
  TransformUnit *next;
  TransformUnit *prev;
  void           init(TCoeff** coeffs
#if SIGN_PREDICTION
    , SignType **signs
#if JVET_Y0141_SIGN_PRED_IMPROVE
    , unsigned **signsScanIdx
#endif
#endif
    , Pel** pltIdxBuf, EnumArray<PLTRunMode*, ChannelType>& runType);
#if SIGN_PREDICTION
  void initSignBuffers(const ComponentID compID);
#endif

  TransformUnit& operator=(const TransformUnit& other);
  void copyComponentFrom  (const TransformUnit& other, const ComponentID compID);
  void checkTuNoResidual( unsigned idx );
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  int  countNonZero();
#endif
  int  getTbAreaAfterCoefZeroOut(ComponentID compID) const;

  CoeffBuf            getCoeffs(const ComponentID id);
  const CCoeffBuf     getCoeffs(const ComponentID id) const;
#if SIGN_PREDICTION
  SignBuf             getCoeffSigns(const ComponentID id);
  const CSignBuf      getCoeffSigns(const ComponentID id) const;
#if JVET_Y0141_SIGN_PRED_IMPROVE
  IdxBuf              getCoeffSignsScanIdx(const ComponentID id);
  const CIdxBuf       getCoeffSignsScanIdx(const ComponentID id) const;
#endif
#endif
  int                 getChromaAdj() const;
  void                setChromaAdj(int i);
  PelBuf              getcurPLTIdx(const ComponentID id);
  const CPelBuf       getcurPLTIdx(const ComponentID id) const;
  PLTtypeBuf          getrunType(const ChannelType id);
  const CPLTtypeBuf   getrunType(const ChannelType id) const;
  PLTescapeBuf        getescapeValue(const ComponentID id);
  const CPLTescapeBuf getescapeValue(const ComponentID id) const;
  Pel                *getPLTIndex(const ComponentID id);
  PLTRunMode*         getRunTypes(const ChannelType id);

private:
  TCoeff *m_coeffs[MAX_NUM_TBLOCKS];
#if SIGN_PREDICTION
  SignType *m_coeffSigns[MAX_NUM_TBLOCKS];
#if JVET_Y0141_SIGN_PRED_IMPROVE
  unsigned *m_coeffSignsIdx[MAX_NUM_TBLOCKS];
#endif
#endif
  Pel    *m_pltIdxBuf[MAX_NUM_TBLOCKS];

  EnumArray<PLTRunMode*, ChannelType> m_runType;
};

// ---------------------------------------------------------------------------
// Utility class for easy for-each like unit traversing
// ---------------------------------------------------------------------------

#include <iterator>

template<typename T>
class UnitIterator
{
private:
  T* m_punit;

public:
  UnitIterator(           ) : m_punit( nullptr ) { }
  UnitIterator( T* _punit ) : m_punit( _punit  ) { }

  typedef T&       reference;
  typedef T const& const_reference;
  typedef T*       pointer;
  typedef T const* const_pointer;

  reference        operator*()                                      { return *m_punit; }
  const_reference  operator*()                                const { return *m_punit; }
  pointer          operator->()                                     { return  m_punit; }
  const_pointer    operator->()                               const { return  m_punit; }

  UnitIterator<T>& operator++()                                     { m_punit = m_punit->next; return *this; }
  UnitIterator<T>  operator++( int )                                { auto x = *this; ++( *this ); return x; }
  bool             operator!=( const UnitIterator<T>& other ) const { return m_punit != other.m_punit; }
  bool             operator==( const UnitIterator<T>& other ) const { return m_punit == other.m_punit; }
};

template<typename T>
class UnitTraverser
{
private:
  T* m_begin;
  T* m_end;

public:
  UnitTraverser(                    ) : m_begin( nullptr ), m_end( nullptr ) { }
  UnitTraverser( T* _begin, T* _end ) : m_begin( _begin  ), m_end( _end    ) { }

  typedef T                     value_type;
  typedef size_t                size_type;
  typedef T&                    reference;
  typedef T const&              const_reference;
  typedef T*                    pointer;
  typedef T const*              const_pointer;
  typedef UnitIterator<T>       iterator;
  typedef UnitIterator<const T> const_iterator;

  iterator        begin()        { return UnitIterator<T>( m_begin ); }
  const_iterator  begin()  const { return UnitIterator<T>( m_begin ); }
  const_iterator  cbegin() const { return UnitIterator<T>( m_begin ); }
  iterator        end()          { return UnitIterator<T>( m_end   ); }
  const_iterator  end()    const { return UnitIterator<T>( m_end   ); }
  const_iterator  cend()   const { return UnitIterator<T>( m_end   ); }
};

typedef UnitTraverser<CodingUnit>     CUTraverser;
typedef UnitTraverser<PredictionUnit> PUTraverser;
typedef UnitTraverser<TransformUnit>  TUTraverser;

typedef UnitTraverser<const CodingUnit>     cCUTraverser;
typedef UnitTraverser<const PredictionUnit> cPUTraverser;
typedef UnitTraverser<const TransformUnit>  cTUTraverser;

#if MULTI_HYP_PRED
struct MEResult
{
  CodingUnit cu;
  PredictionUnit pu;
  uint32_t bits;
  Distortion cost;
  PelUnitBuf* predBuf;
  int8_t predBufIdx;
  MEResult() { predBuf = nullptr; predBufIdx = -1; }
};
typedef std::vector<MEResult> MEResultVec;
#endif
#endif

