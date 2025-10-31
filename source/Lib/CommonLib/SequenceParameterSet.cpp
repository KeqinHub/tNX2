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

#include "CommonDef.h"
#include "SequenceParameterSet.h"

ReferencePictureList::ReferencePictureList(const bool interLayerPicPresentFlag)
  : m_numberOfShorttermPictures(0)
  , m_numberOfLongtermPictures(0)
  , m_numberOfActivePictures(MAX_INT)
  , m_ltrpInSliceHeaderFlag(0)
  , m_interLayerPresentFlag(interLayerPicPresentFlag)
  , m_numberOfInterLayerPictures(0)
{
  ::memset(m_isLongtermRefPic, 0, sizeof(m_isLongtermRefPic));
  ::memset(m_refPicIdentifier, 0, sizeof(m_refPicIdentifier));
  ::memset(m_POC, 0, sizeof(m_POC));
  ::memset( m_isInterLayerRefPic, 0, sizeof( m_isInterLayerRefPic ) );
  ::memset( m_interLayerRefPicIdx, 0, sizeof( m_interLayerRefPicIdx ) );

  ::memset(m_deltaPOCMSBCycleLT, 0, sizeof(m_deltaPOCMSBCycleLT));
  ::memset(m_deltaPocMSBPresentFlag, 0, sizeof(m_deltaPocMSBPresentFlag));
}

ReferencePictureList::~ReferencePictureList()
{
}

void ReferencePictureList::setRefPicIdentifier( int idx, int identifier, bool isLongterm, bool isInterLayerRefPic, int interLayerIdx )
{
  m_refPicIdentifier[idx] = identifier;
  m_isLongtermRefPic[idx] = isLongterm;

  m_deltaPocMSBPresentFlag[idx] = false;
  m_deltaPOCMSBCycleLT[idx] = 0;

  m_isInterLayerRefPic[idx] = isInterLayerRefPic;
  m_interLayerRefPicIdx[idx] = interLayerIdx;
}

int ReferencePictureList::getRefPicIdentifier(int idx) const
{
  return m_refPicIdentifier[idx];
}


bool ReferencePictureList::isRefPicLongterm(int idx) const
{
  return m_isLongtermRefPic[idx];
}

void ReferencePictureList::setPOC(int idx, int POC)
{
  m_POC[idx] = POC;
}

int ReferencePictureList::getPOC(int idx) const
{
  return m_POC[idx];
}

void ReferencePictureList::setNumberOfActivePictures(int numberActive)
{
  m_numberOfActivePictures = numberActive;
}

int ReferencePictureList::getNumberOfActivePictures() const
{
  return m_numberOfActivePictures;
}

void ReferencePictureList::printRefPicInfo() const
{
  //DTRACE(g_trace_ctx, D_RPSINFO, "RefPics = { ");
  printf("RefPics = { ");
  int numRefPic = getNumRefEntries();
  for (int ii = 0; ii < numRefPic; ii++)
  {
    //DTRACE(g_trace_ctx, D_RPSINFO, "%d%s ", m_refPicIdentifier[ii], (m_isLongtermRefPic[ii] == 1) ? "[LT]" : "[ST]");
    printf("%d%s ", m_refPicIdentifier[ii], (m_isLongtermRefPic[ii] == 1) ? "[LT]" : "[ST]");
  }
  //DTRACE(g_trace_ctx, D_RPSINFO, "}\n");
  printf("}\n");
}


SPSRExt::SPSRExt()
 : m_transformSkipRotationEnabledFlag   (false)
 , m_transformSkipContextEnabledFlag    (false)
 , m_extendedPrecisionProcessingFlag    (false)
 , m_tsrcRicePresentFlag                (false)
 , m_highPrecisionOffsetsEnabledFlag    (false)
 , m_rrcRiceExtensionEnableFlag         (false)
 , m_persistentRiceAdaptationEnabledFlag(false)
 , m_reverseLastSigCoeffEnabledFlag     (false)
 , m_cabacBypassAlignmentEnabledFlag    (false)
{
}

void ChromaQpMappingTable::setParams(const ChromaQpMappingTableParams &params, const int qpBdOffset)
{
  m_qpBdOffset = qpBdOffset;
  m_sameCQPTableForAllChromaFlag = params.m_sameCQPTableForAllChromaFlag;
  m_numQpTables = params.m_numQpTables;

  for (int i = 0; i < MAX_NUM_CQP_MAPPING_TABLES; i++)
  {
    m_numPtsInCQPTableMinus1[i] = params.m_numPtsInCQPTableMinus1[i];
    m_deltaQpInValMinus1[i] = params.m_deltaQpInValMinus1[i];
    m_qpTableStartMinus26[i] = params.m_qpTableStartMinus26[i];
    m_deltaQpOutVal[i] = params.m_deltaQpOutVal[i];
  }
}
void ChromaQpMappingTable::deriveChromaQPMappingTables()
{
  for (int i = 0; i < getNumQpTables(); i++)
  {
    const int qpBdOffsetC = m_qpBdOffset;
    const int numPtsInCQPTableMinus1 = getNumPtsInCQPTableMinus1(i);
    std::vector<int> qpInVal(numPtsInCQPTableMinus1 + 2), qpOutVal(numPtsInCQPTableMinus1 + 2);

    qpInVal[0] = getQpTableStartMinus26(i) + 26;
    qpOutVal[0] = qpInVal[0];
    for (int j = 0; j <= getNumPtsInCQPTableMinus1(i); j++)
    {
      qpInVal[j + 1] = qpInVal[j] + getDeltaQpInValMinus1(i, j) + 1;
      qpOutVal[j + 1] = qpOutVal[j] + getDeltaQpOutVal(i, j);
    }

    for (int j = 0; j <= getNumPtsInCQPTableMinus1(i); j++)
    {
      CHECK(qpInVal[j]  < -qpBdOffsetC || qpInVal[j]  > MAX_QP, "qpInVal out of range");
      CHECK(qpOutVal[j] < -qpBdOffsetC || qpOutVal[j] > MAX_QP, "qpOutVal out of range");
    }

    m_chromaQpMappingTables[i][qpInVal[0]] = qpOutVal[0];
    for (int k = qpInVal[0] - 1; k >= -qpBdOffsetC; k--)
    {
      m_chromaQpMappingTables[i][k] = Clip3(-qpBdOffsetC, MAX_QP, m_chromaQpMappingTables[i][k + 1] - 1);
    }
    for (int j = 0; j <= numPtsInCQPTableMinus1; j++)
    {
      int sh = (getDeltaQpInValMinus1(i, j) + 1) >> 1;
      for (int k = qpInVal[j] + 1, m = 1; k <= qpInVal[j + 1]; k++, m++)
      {
        m_chromaQpMappingTables[i][k] = m_chromaQpMappingTables[i][qpInVal[j]]
          + ((qpOutVal[j + 1] - qpOutVal[j]) * m + sh) / (getDeltaQpInValMinus1(i, j) + 1);
      }
    }
    for (int k = qpInVal[numPtsInCQPTableMinus1 + 1] + 1; k <= MAX_QP; k++)
    {
      m_chromaQpMappingTables[i][k] = Clip3(-qpBdOffsetC, MAX_QP, m_chromaQpMappingTables[i][k - 1] + 1);
    }
  }
}

SPS::SPS()
  : m_spsId(0)
  , m_vpsId(0)
  , m_layerId(0)
  , m_affineAmvrEnabledFlag(false)
  , m_DMVR(false)
  , m_MMVD(false)
#if JVET_AA0061_IBC_MBVD
  , m_ibcMbvd                 ( false )
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AA0070_RRIBC
  , m_rribc                   ( false )
#endif
  , m_ibcMerge                ( false )
#endif
#if JVET_AC0112_IBC_CIIP
  , m_ibcCiip                 ( false )
#endif
#if JVET_AC0112_IBC_GPM
  , m_ibcGpm                  ( false )
#endif
#if JVET_AC0112_IBC_LIC
  , m_ibcLic                  ( false )
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  , m_bvdPred                 ( false )
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  , m_itmpLicExtension        ( false )
#endif
  , m_sbt(false)
#if JVET_AI0050_SBT_LFNST
  , m_sbtLfnst(false)
#endif
#if JVET_AI0050_INTER_MTSS
  , m_interMtss(false)
#endif
#if JVET_AH0135_TEMPORAL_PARTITIONING
  , m_enableMaxMttIncrease(false)
#endif
  , m_maxSubLayers(1)
  , m_ptlDpbHrdParamsPresentFlag(1)
  , m_subLayerDpbParamsFlag(0)
  // Structure
  , m_maxWidthInLumaSamples(352)
  , m_maxHeightInLumaSamples(288)
  , m_subPicInfoPresentFlag(false)
  , m_numSubPics(1)
  , m_independentSubPicsFlag(false)
  , m_subPicSameSizeFlag(false)
  , m_subPicIdMappingExplicitlySignalledFlag(false)
  , m_subPicIdMappingPresentFlag(false)
  , m_subPicIdLen(16)
  , m_log2MinCodingBlockSize(2)
  , m_CTUSize(0)
  , m_minQT{ 0, 0, 0 }
  , m_maxMTTHierarchyDepth{ MAX_BT_DEPTH, MAX_BT_DEPTH_INTER, MAX_BT_DEPTH_C }
  , m_maxBTSize{ 0, 0, 0 }
  , m_maxTTSize{ 0, 0, 0 }
  , m_maxCuWidth(32)
  , m_maxCuHeight(32)
  , m_numRpl{ 0, 0 }
  , m_rpl1CopyFromRpl0Flag(false)
  , m_rpl1IdxPresentFlag(false)
  , m_allRplEntriesHasSameSignFlag(true)
  , m_longTermRefsPresent(false)
  // Tool list
#if JVET_AL0160_SBSMVP
  , m_spatialMVPEnabledFlag     (false)
#endif
  , m_transformSkipEnabledFlag(false)
  , m_log2MaxTransformSkipBlockSize(2)
  , m_bdpcmEnabledFlag(false)
  , m_jointCbCrEnabledFlag(false)
  , m_entropyCodingSyncEnabledFlag(false)
  , m_entryPointPresentFlag(false)
  , m_sbtmvpEnabledFlag(false)
  , m_bdofEnabledFlag(false)
  , m_fpelMmvdEnabledFlag(false)
  , m_bdofControlPresentInPhFlag(false)
  , m_dmvrControlPresentInPhFlag(false)
  , m_profControlPresentInPhFlag(false)
  , m_bitsForPoc(8)
  , m_pocMsbCycleFlag(false)
  , m_pocMsbCycleLen(1)
  , m_numExtraPHBytes(0)
  , m_numExtraSHBytes(0)
  , m_numLongTermRefPicSPS(0)
  , m_log2MaxTbSize(6)
  , m_useWeightPred(false)
  , m_useWeightedBiPred(false)
  , m_saoEnabledFlag(false)
  , m_temporalIdNestingFlag(false)
  , m_scalingListEnabledFlag(false)
  , m_virtualBoundariesEnabledFlag(0)
  , m_virtualBoundariesPresentFlag(0)
  , m_numVerVirtualBoundaries(0)
  , m_numHorVirtualBoundaries(0)
  , m_generalHrdParametersPresentFlag(false)
  , m_fieldSeqFlag(false)
  , m_vuiParametersPresentFlag(false)
  , m_vuiParameters()
  , m_wrapAroundEnabledFlag(false)
  , m_ibcFlag(0)
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  , m_IBCFracFlag(0)
  , m_IBCFlagInterSlice(0)
#endif
  , m_PLTMode(0)
  , m_lmcsEnabled(false)
  , m_AMVREnabledFlag(false)
  , m_LMChroma(false)
#if INTRA_CHROMA_CCCM
  , m_cccm(false)
#endif
#if JVET_AD0188_CCP_MERGE
  , m_intraCcpMerge(false)
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  , m_maxNumCcpMergeAdjustCand( 0 )
#endif
#if JVET_AA0126_GLM
  , m_glm(false)
#endif
  , m_horCollocatedChromaFlag(true)
  , m_verCollocatedChromaFlag(false)
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  , m_intraLfnstISlice(false)
  , m_intraLfnstPBSlice(false)
  , m_interLfnst(false)
#else
  , m_lfnst(false)
#endif
#if JVET_AC0130_NSPT
  , m_nspt(false)
#endif
#if JVET_W0119_LFNST_EXTENSION
  , m_lfnstExt(false)
#endif
  , m_Affine(false)
  , m_AffineType(false)
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  , m_useAltCost(true)
#endif
  , m_PROF(false)
#if AFFINE_MMVD
  , m_AffineMmvd(false)
#endif
  , m_ciip(false)
#if CIIP_EXTENSION && TIMD
  , m_ciipTimd(false)
#endif
#if JVET_AG0135_AFFINE_CIIP
  , m_ciipAffine(false)
#endif
  , m_Geo(false)
#if GPM_EXTENSION
  , m_GeoIntra(false)
  , m_GeoMmvd(false)
  , m_GeoAdaptBlend(false)
  , m_GeoBi(false)
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
    ,m_geoShapeAdapt(false)
#endif
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  , m_inloopOffsetRefineFlag( false )
  , m_inloopOffsetRefineFunc( 0 )
#endif
#if ENABLE_OBMC
  , m_OBMC( false )
#endif
#if INTER_LIC
  , m_licEnabledFlag(false)
  , m_mergeOppositeLic(false)
  , m_mergeAffOppositeLic(false)
#if JVET_AG0276_NLIC
  , m_altLM(false)
  , m_affAltLM(false)
#endif
#endif
  , m_ladfEnabled(false)
  , m_ladfNumIntervals(0)
  , m_ladfQpOffset{ 0 }
  , m_ladfIntervalLowerBound{ 0 }
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
  , m_intraMtsOneCand(false)
#endif
#if INTRA_MTS_MAX_SIZE_CFG
  , m_intraMtsMaxSize           ( 64 )
#endif
#if JVET_AA0133_INTER_MTS_OPT
  , m_interMtsMaxSize(32)
#endif
#if MULTI_HYP_PRED
  , m_InterMultiHyp(false)
  , m_maxNumAddHyps(0)
  , m_numAddHypWeights(0)
  , m_maxNumAddHypRefFrames(0)
#endif
  , m_MRL(false)
  , m_MIP(false)
#if IBC_ARMC_TM
  , m_ARMC(false)
#endif
#if JVET_AK0059_MDIP
  , m_mdip(false)
#endif
#if DIMD
  , m_dimd(false)
  , m_obic(false)
#endif
#if TIMD
  , m_timd(false)
#endif
#if SGPM
  , m_sgpm(false)
#endif
#if INTRA_TMP
, m_intraTMP                  ( false )
, m_intraTmpMaxSize           ( 64 )
#endif
#if JVET_AD0085_MPM_SORTING
  , m_mpmSorting              (false)
#endif
#if TMRL
  , m_tmrl(false)
#endif
#if EIP
, m_eip(false)
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  , m_intraPredBf( false )
#endif
  , m_GDREnabledFlag(true)
  , m_SubLayerCbpParametersPresentFlag(true)
  , m_rprEnabledFlag(false)
  , m_resChangeInClvsEnabledFlag(false)
  , m_interLayerPresentFlag(false)
  , m_gopBasedRPREnabledFlag(false)
  , m_maxNumMergeCand(MRG_MAX_NUM_CANDS)
  , m_maxNumAffineMergeCand(AFFINE_MRG_MAX_NUM_CANDS)
#if INTER_LIC
  , m_maxNumOppositeLicMergeCand(REG_MRG_MAX_NUM_CANDS_OPPOSITELIC)
  , m_maxNumAffineOppositeLicMergeCand(AFF_MRG_MAX_NUM_CANDS_OPPOSITELIC)
#endif
  , m_maxNumIBCMergeCand(IBC_MRG_MAX_NUM_CANDS)
  , m_maxNumGeoCand(0)
#if GPM_EXTENSION
  , m_numGpmAffCand(0)
  , m_maxNumGpmAffCand(0)
#endif
#if ADAPT_DMVR
    , m_maxNumBMMergeCand(BM_MRG_MAX_NUM_CANDS)
#endif
  , m_scalingMatrixAlternativeColourSpaceDisabledFlag(false)
  , m_scalingMatrixDesignatedColourSpaceFlag(true)
  , m_disableScalingMatrixForLfnstBlks(true)
#if JVET_Z0135_TEMP_CABAC
    , m_tempCabacInitMode(0)
#endif
{
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    m_alfScaleMode = 0;
    m_alfScalePrevEnabled = false;
#endif
#if JVET_AK0065_TALF
    m_talf = false;
#endif
  m_bitDepths.fill(8);
  m_internalMinusInputBitDepth.fill(0);
  for(int ch=0; ch<MAX_NUM_CHANNEL_TYPE; ch++)
  {
    m_qpBDOffset   [ch] = 0;
  }

  for ( int i = 0; i < MAX_TLAYER; i++ )
  {
    m_maxLatencyIncreasePlus1[i] = 0;
    m_maxDecPicBuffering[i]      = 1;
    m_maxNumReorderPics[i]    = 0;
  }
#if NN_COMMON_SPS
  for (int i = 0; i < MAX_NUM_NNLF_UNIFIED_INFER_GRANULARITY; i++) 
  {
    m_nnlfUnifiedInferSize[i] = 256;
  }
#endif
  ::memset(m_ltRefPicPocLsbSps, 0, sizeof(m_ltRefPicPocLsbSps));
  ::memset(m_usedByCurrPicLtSPSFlag, 0, sizeof(m_usedByCurrPicLtSPSFlag));
  ::memset(m_virtualBoundariesPosX, 0, sizeof(m_virtualBoundariesPosX));
  ::memset(m_virtualBoundariesPosY, 0, sizeof(m_virtualBoundariesPosY));
  ::memset(m_ppsValidFlag, 0, sizeof(m_ppsValidFlag));
}

SPS::~SPS()
{
}

void SPS::setNumSubPics(const uint32_t u)
{
  CHECK( u >= MAX_NUM_SUB_PICS, "Maximum number of subpictures exceeded" );
  m_numSubPics = u;
  m_subPicCtuTopLeftX.resize(m_numSubPics);
  m_subPicCtuTopLeftY.resize(m_numSubPics);
  m_subPicWidth.resize(m_numSubPics);
  m_subPicHeight.resize(m_numSubPics);
  m_subPicTreatedAsPicFlag.resize(m_numSubPics);
  m_loopFilterAcrossSubpicEnabledFlag.resize(m_numSubPics);
  m_subPicId.resize(m_numSubPics);
}

void SPS::createRplList(const RefPicList l, const int numRPL)
{
  m_rplList[l].destroy();
  m_rplList[l].create(numRPL);
  m_numRpl[l]          = numRPL;
  m_rpl1IdxPresentFlag = m_numRpl[REF_PIC_LIST_0] != m_numRpl[REF_PIC_LIST_1];
}
